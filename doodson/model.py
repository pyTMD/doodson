#!/usr/bin/env python
"""
model.py
Written by Tyler Sutterley (11/2026)
Base classes for estimating tidal constituents using hydrodynamic
modeling on Arakawa-C grids

Following the OTIS convention, the u nodes are located on the western
faces and the v nodes are located on the southern faces of the zeta cells

    +-- v --+
    |       |
    u   h   u
    |       |
    +-- v --+

Solves the linearized shallow water equations for volume transports
(:math:`U`, :math:`V`) and elevations (:math:`\\zeta`)

    dU/dt - fV + gH(1 - beta) dz/dx + kappa U - nu del2 U = gH dz_eq/dx
    dV/dt + fU + gH(1 - beta) dz/dy + kappa V - nu del2 V = gH dz_eq/dy
    dz/dt + dU/dx + dV/dy = 0

Gravity is evaluated at the zeta nodes inside the pressure gradients
in order to conserve energy with latitudinally varying gravity

If prescribing self-attraction and loading (SAL) elevations,
the SAL elevations are added to the forcing and beta defaults to zero

    dU/dt - fV + gH(1-beta) dz/dx + kappa U - nu del2 U = gH d(z_eq + z_sal)/dx
    dV/dt + fU + gH(1-beta) dz/dy + kappa V - nu del2 V = gH d(z_eq + z_sal)/dy

REFERENCES:
    G. D. Egbert and S. Erofeeva, "Efficient Inverse Modeling of Barotropic
        Ocean Tides", Journal of Atmospheric and Oceanic Technology, (2002).

PYTHON DEPENDENCIES:
    numpy: Scientific Computing Tools For Python
        https://numpy.org
        https://numpy.org/doc/stable/user/numpy-for-matlab-users.html
    scipy: Scientific Tools for Python
        https://docs.scipy.org/doc/
    pyproj: Python interface to PROJ library
        https://pypi.org/project/pyproj/
        https://pyproj4.github.io/pyproj/
    xarray: N-D labeled arrays and datasets in Python
        https://docs.xarray.dev/en/stable/

PROGRAM DEPENDENCIES:
    constituents.py: calculates constituent parameters and nodal arguments
    earth.py: calculates Earth parameters and Body Tide Love numbers
    spatial.py: utilities for working with geospatial data

UPDATE HISTORY:
    Updated 11/2026: merge c-grid class into this module
        add radiative (Flather-type) open boundary conditions
        add third-order upstream-biased momentum advection
        advect velocities at u and v nodes to stabilize thin cells
        allow spatially variable quadratic drag coefficients
        add bathymetry and masks for u and v nodes
        build linear operators for transports
        output solutions as xarray DataTrees
        read amplitudes from Cartwright-Tayler-Edden tables
            for constituents not included in the original tables
        use U and V for the transport groups to match pyTMD
        weight Coriolis operators to conserve energy with varying depth
        use total water depth for advection and finite amplitude forcing
        remove unused gravity wave speed function
        evaluate gravity at zeta nodes within the pressure gradients
        can prescribe self-attraction and loading (SAL) elevations
        add functions to rotate transports to zonal and meridional
        change invariant to have xarray DataArrays for coordinates
        add function to interpolate xarray Datasets to grid nodes
    Updated 10/2025: use refactored EarthDatum class in spatial module
    Updated 05/2024: make subscriptable and allow item assignment
    Written 02/2024
"""

from __future__ import annotations

import functools
import pyproj
import numpy as np
import scipy.sparse
import scipy.sparse.linalg
import xarray as xr
import pyTMD.constituents
import pyTMD.earth
import pyTMD.math
from pyTMD.utilities import reify

__all__ = [
    "CGrid",
    "BaseModel",
]


class CGrid:
    r"""
    Class for setting up finite difference grids for tidal modeling
    on an Arakawa-C grid

    Parameters
    ----------
    extent: list, tuple or np.ndarray
        spatial extent of the grid
    spacing: list, tuple or np.ndarray
        grid spacing
    crs: int, str, pyproj.CRS or NoneType, default None
        Coordinate Reference System definition
    a_axis: float, default 6378137.0
        Semi-major axis of the Earth's ellipsoid (m)
    flat: float, default 1.0/298.257223563
        Flattening of the Earth's ellipsoid
    GM: float, default 3.986004418e14
        Geocentric Gravitational Constant (m\ :sup:`3`/s\ :sup:`2`)
    gamma: float, default 9.80665
        standard gravitational acceleration (m/s\ :sup:`2`)
    Omega: float, default 7.292115e-5
        average angular rotation rate of the Earth (radians/s)
    assume_spherical: bool, default True
        use a spherical Earth for the step sizes of geographic grids
    dry_height: float, default 0.0
        maximum height above sea level (negative bathymetry) of cells
        that are included as valid nodes for wetting and drying (m)
    """

    # 360 degrees
    turndeg = 360.0

    def __init__(self, **kwargs):
        # set initial attributes
        self.extent: list | tuple | np.ndarray = [None, None, None, None]
        self.spacing: list | tuple | np.ndarray = [None, None]
        # set the spatial projection reference information
        crs = kwargs.get("crs", 4326)
        self.crs = pyproj.CRS.from_user_input(crs)
        # get geodetic parameters
        geod = self.crs.get_geod()
        if geod is None:
            raise ValueError(f"Unable to get the ellipsoid for {self.crs.name}")
        self.a_axis = geod.a
        self.flat = geod.f
        self.ecc1 = np.sqrt(geod.es)
        # model parameters and constants
        # Geocentric Gravitational Constant [m^3/s^2]
        self.GM = 3.986004418e14
        # standard gravitational acceleration [m/s^2]
        # (World Meteorological Organization)
        self.gamma = 9.80665
        # average angular rotation rate of the Earth [rad/s]
        self.Omega = 7292115e-11
        # use a spherical Earth for geographic step sizes
        self.assume_spherical = True
        # maximum height of cells that can be wetted [m]
        self.dry_height = 0.0
        # set optional fields or redefine constants
        for key, val in kwargs.items():
            # coordinate reference system has already been set
            if key == "crs":
                continue
            setattr(self, key, val)
        # validate inputs
        self.__validate__()

    def get_latlon(self, x: np.ndarray, y: np.ndarray):
        """
        Get the latitude and longitude of grid cells

        Parameters
        ----------
        x: np.ndarray
            x-coordinates of grid cells
        y: np.ndarray
            y-coordinates of grid cells

        Returns
        -------
        longitude: np.ndarray
            longitude coordinates of grid cells
        latitude: np.ndarray
            latitude coordinates of grid cells
        """
        # target spatial reference (WGS84 latitude and longitude)
        target_crs = pyproj.CRS.from_user_input(4326)
        # create transformation
        transformer = pyproj.Transformer.from_crs(
            self.crs, target_crs, always_xy=True
        )
        # create meshgrid of points in original projection
        xgrid, ygrid = np.meshgrid(x, y)
        # convert coordinates to latitude and longitude
        longitude, latitude = transformer.transform(xgrid, ygrid)
        # return the latitude and longitude of the grid cells
        return longitude, latitude

    def get_step_size(self, x: np.ndarray, y: np.ndarray):
        """Calculate the step size of the grid cells in meters

        Parameters
        ----------
        x: np.ndarray
            x-coordinates of grid cells
        y: np.ndarray
            y-coordinates of grid cells

        Returns
        -------
        dx: np.ndarray
            step size in the x-direction (m)
        dy: np.ndarray
            step size in the y-direction (m)
        """
        from pyTMD.spatial import scale_factors

        # get PROJ4 parameters for dataset projection
        crs = self.crs.to_dict()
        lat_ts = crs.get("lat_ts")
        # Get the latitude and longitude of grid cells
        longitude, latitude = self.get_latlon(x, y)
        # calculate areas based on the coordinate reference system
        if self.is_geographic and self.assume_spherical:
            # geographic coordinates (spherical Earth model)
            # calculate the step sizes in radians
            dlmda = np.radians(np.abs(x[1] - x[0]))
            dth = np.radians(np.abs(y[1] - y[0]))
            # convert the step sizes to meters
            dx = self.rad_e * dlmda * np.cos(np.radians(latitude))
            dy = self.rad_e * dth * np.ones_like(latitude)
        elif self.is_geographic:
            # geographic coordinates (ellipsoidal Earth model)
            # square of the first numerical eccentricity
            e12 = np.power(self.ecc1, 2)
            # calculate the step sizes in radians
            dlmda = np.radians(np.abs(x[1] - x[0]))
            dth = np.radians(np.abs(y[1] - y[0]))
            # colatitude in radians
            th = np.radians(90.0 - latitude)
            W2 = 1.0 - e12 * np.cos(th) ** 2
            # radius of curvature in prime vertical direction (east-west)
            N = self.a_axis / np.sqrt(W2)
            # radius of curvature in meridional direction (north-south)
            M = self.a_axis * (1.0 - e12) / np.power(W2, 1.5)
            # convert the step sizes to meters
            dy = M * dth
            dx = N * np.sin(th) * dlmda
        elif self.is_stereographic and lat_ts is not None:
            # stereographic projection
            # latitude of true scale for the scaling factors
            ps_scale = scale_factors(
                latitude,
                flat=self.flat,
                reference_latitude=lat_ts,
                metric="distance",
            )
            # calculate the step sizes in meters
            # taking into account the mapping distortion
            dx = self.axis_scale * ps_scale * np.abs(x[1] - x[0])
            dy = self.axis_scale * ps_scale * np.abs(y[1] - y[0])
        else:
            # scale factors along the parallels and meridians
            factors = pyproj.Proj(self.crs).get_factors(
                longitude, latitude, errcheck=True
            )
            # convert scale factors to be multiplicative
            parallel_scale = 1.0 / factors.parallel_scale
            meridional_scale = 1.0 / factors.meridional_scale
            # calculate the step sizes in meters
            # taking into account the mapping distortion
            dx = self.axis_scale * parallel_scale * np.abs(x[1] - x[0])
            dy = self.axis_scale * meridional_scale * np.abs(y[1] - y[0])
        # return the grid cell step sizes
        return (dx, dy)

    @classmethod
    def initialize(cls, hz: xr.DataArray, **kwargs):
        """
        Construct a grid from a bathymetry data array

        Parameters
        ----------
        hz: xr.DataArray
            bathymetry at grid centers (m)
        kwargs: dict
            keyword arguments for the grid constructor

        Returns
        -------
        cls: class
            CGrid instance initialized with the bathymetry
        """
        # enforce dimension order and ascending coordinates
        hz = hz.transpose("y", "x").sortby(["y", "x"])
        # need at least two cells in each direction to get the spacing
        if (hz.sizes["x"] < 2) or (hz.sizes["y"] < 2):
            raise ValueError("Grid is too small to calculate spacing")
        # get coordinate reference system
        kwargs.setdefault("crs", hz.attrs.get("crs", 4326))
        # calculate the grid spacing
        dx = float(hz.x[1] - hz.x[0])
        dy = float(hz.y[1] - hz.y[0])
        kwargs["spacing"] = [dx, dy]
        # calculate the grid extent
        kwargs["extent"] = [
            float(hz.x[0]) - dx / 2.0,
            float(hz.x[-1]) + dx / 2.0,
            float(hz.y[0]) - dy / 2.0,
            float(hz.y[-1]) + dy / 2.0,
        ]
        # initialize the model with the bathymetry data
        return cls(**kwargs).update(hz)

    def update(self, hz: np.ndarray, mask: np.ndarray | None = None):
        """
        Set the bathymetry (water column thickness) and the
        valid (wet) mask for zeta nodes on a C-grid

        Parameters
        ----------
        hz: np.ndarray or xr.DataArray
            bathymetry at grid centers (m)
        mask: np.ndarray, xr.DataArray or None, default None
            valid (wet) mask at grid centers

            Default is where the bathymetry is greater than
            the negative of ``dry_height``
        """
        # enforce dimension order and check against the grid
        hz = self._organize(hz, "Bathymetry", dtype=np.float64)
        # replace invalid values
        self.hz = np.where(np.isfinite(hz), hz, 0.0)
        # construct the mask for zeta nodes
        # (including cells that can be wetted)
        valid = np.isfinite(hz) & (self.hz > -self.dry_height)
        if self.dry_height == 0.0:
            valid &= self.hz > 0
        if mask is None:
            # find where bathymetry is greater than -dry_height
            self.mask_z = valid.astype(int)
        else:
            # validate input mask and combine with bathymetry mask
            mask = self._organize(mask, "Mask", dtype=bool)
            self.mask_z = (mask & valid).astype(int)
        return self

    def _organize(self, val, name: str, dtype=np.float64) -> np.ndarray:
        """
        Validate a field and organize its dimensions

        Parameters
        ----------
        val: np.ndarray or xr.DataArray
            data field
        name: str
            description of the field for error messages
        dtype: np.dtype, default np.float64
            output data type

        Returns
        -------
        val: np.ndarray
            reorganized data field
        """
        # enforce dimension order and ascending coordinates
        if isinstance(val, xr.DataArray):
            val = val.transpose("y", "x").sortby(["y", "x"])
        # convert to array in data type
        val = np.asarray(val, dtype=dtype)
        # check dimensions against the grid
        if val.shape != self.shape:
            raise ValueError(f"{name} {val.shape} does not match {self.shape}")
        return val

    def _mask_nodes(self, node: str):
        """Flattened mask of nodes"""
        return getattr(self, f"mask_{node}").flatten().astype(bool)

    def _west(self, field: np.ndarray, fill: float = 0.0):
        """Shift a field on the zeta grid to get the western neighbor"""
        shifted = np.roll(field, 1, axis=1)
        if not self.is_global:
            shifted[:, 0] = fill
        return shifted

    def _south(self, field: np.ndarray, fill: float = 0.0):
        """Shift a field on the zeta grid to get the southern neighbor"""
        shifted = np.roll(field, 1, axis=0)
        shifted[0, :] = fill
        return shifted

    def _east(self, field: np.ndarray, fill: float = 0.0):
        """Shift a field on the zeta grid to get the eastern neighbor"""
        shifted = np.roll(field, -1, axis=1)
        if not self.is_global:
            shifted[:, -1] = fill
        return shifted

    def _north(self, field: np.ndarray, fill: float = 0.0):
        """Shift a field on the zeta grid to get the northern neighbor"""
        shifted = np.roll(field, -1, axis=0)
        shifted[-1, :] = fill
        return shifted

    @property
    def mask_u(self) -> np.ndarray:
        """Valid (wet) mask for u nodes (western faces)"""
        return self.mask_z * self._west(self.mask_z)

    @property
    def mask_v(self) -> np.ndarray:
        """Valid (wet) mask for v nodes (southern faces)"""
        return self.mask_z * self._south(self.mask_z)

    @property
    def hu(self) -> np.ndarray:
        """Bathymetry at u nodes (m)"""
        return self.mask_u * 0.5 * (self.hz + self._west(self.hz))

    @property
    def hv(self) -> np.ndarray:
        """Bathymetry at v nodes (m)"""
        return self.mask_v * 0.5 * (self.hz + self._south(self.hz))

    # grid dimensions
    @property
    def ny(self) -> int:
        """Number of nodes in the y-direction of the zeta grid"""
        # calculate y dimensions with extents
        tmp = (self.extent[3] - self.extent[2]) / np.abs(self.spacing[1])
        return int(np.rint(tmp))

    @property
    def nx(self) -> int:
        """Number of nodes in the x-direction of the zeta grid"""
        # calculate x dimensions with extents
        tmp = (self.extent[1] - self.extent[0]) / np.abs(self.spacing[0])
        return int(np.rint(tmp))

    @property
    def shape(self) -> tuple:
        """Shape of the zeta grid"""
        return (self.ny, self.nx)

    @property
    def ndim(self) -> int:
        """Number of dimensions in the grid"""
        return len(self.shape)

    @property
    def size(self) -> int:
        """Total number of nodes in the zeta grid"""
        return np.prod(self.shape)

    @property
    def is_geographic(self) -> bool:
        """Defines if the grid is geographic"""
        return self.crs.is_geographic

    @property
    def is_projected(self) -> bool:
        """Defines if the grid is projected"""
        return self.crs.is_projected

    @property
    def is_stereographic(self) -> bool:
        """Defines if the grid is in a stereographic projection"""
        grid_mapping_name = self._cf.get("grid_mapping_name", "")
        return self.is_projected and ("stereo" in grid_mapping_name)

    @property
    def is_global(self) -> bool:
        """Defines if the grid is global in terms of longitude"""
        return self.crs.is_geographic and np.isclose(
            self.x_z[-1] - self.x_z[0], self.turndeg - self.spacing[0]
        )

    @property
    def rad_e(self) -> float:
        """Radius of the Earth with same volume as ellipsoid (m)"""
        return self._ellipsoid.rad_e

    @property
    def _ellipsoid(self):
        """Ellipsoidal parameters based on user definitions"""
        return pyTMD.earth.EarthDatum(
            ellipsoid=None,
            a_axis=self.a_axis,
            flat=self.flat,
            GM=self.GM,
            omega=self.Omega,
        )

    @property
    def _cf(self) -> dict:
        """CF Convention metadata for the coordinate reference system"""
        return self.crs.to_cf()

    @property
    def area_of_use(self) -> str | None:
        """Area of use from the CRS"""
        if self.crs.area_of_use is not None:
            return self.crs.area_of_use.name.replace(".", "").lower()

    @property
    def axis_units(self) -> str:
        """Units of the coordinate axes from the CRS"""
        return self.crs.axis_info[0].unit_name

    @property
    def axis_scale(self) -> float:
        """Conversion factor from the CRS axis units to meters"""
        return self.crs.axis_info[0].unit_conversion_factor

    @reify
    def axis_unit_vectors(self) -> dict:
        """
        Unit vectors of the grid x and y axes at zeta nodes as
        local eastward and northward components
        """
        lon, lat = self.get_latlon(self.x_z, self.y_z)
        factors = pyproj.Proj(self.crs).get_factors(lon, lat)
        # colatitude in radians
        th = np.radians(90.0 - lat)
        # calculate normalized radii of curvature in the
        # prime vertical (N) and meridional (M) directions
        e12 = np.power(self.ecc1, 2)
        W2 = 1.0 - e12 * np.cos(th) ** 2
        # radius of curvature in prime vertical direction (east-west)
        N = 1.0 / np.sqrt(W2)
        # radius of curvature in meridional direction (north-south)
        M = (1.0 - e12) / np.power(W2, 1.5)
        # ignore division errors (occur at the poles)
        with np.errstate(divide="ignore", invalid="ignore"):
            # use Jacobian of grid coordinates with respect to
            # eastward and northward ground distances
            a = factors.dx_dlam / (N * np.sin(th))
            b = factors.dx_dphi / M
            c = factors.dy_dlam / (N * np.sin(th))
            d = factors.dy_dphi / M
            # inverse Jacobian: ground displacements of unit grid steps
            yn = a / np.hypot(a, b)
            ye = -b / np.hypot(a, b)
            xn = -c / np.hypot(c, d)
            xe = d / np.hypot(c, d)
        return dict(x=(xe, xn), y=(ye, yn))

    @property
    def x_z(self):
        """x-coordinates for zeta nodes on an Arakawa C-grid"""
        return (
            self.extent[0]
            + self.spacing[0] * np.arange(self.shape[1])
            + self.spacing[0] / 2.0
        )

    @property
    def y_z(self):
        """y-coordinates for zeta nodes on an Arakawa C-grid"""
        return (
            self.extent[2]
            + self.spacing[1] * np.arange(self.shape[0])
            + self.spacing[1] / 2.0
        )

    @property
    def x_u(self):
        """x-coordinates for U nodes on an Arakawa C-grid"""
        return self.extent[0] + self.spacing[0] * np.arange(self.shape[1])

    @property
    def y_u(self):
        """y-coordinates for U nodes on an Arakawa C-grid"""
        return (
            self.extent[2]
            + self.spacing[1] * np.arange(self.shape[0])
            + self.spacing[1] / 2.0
        )

    @property
    def x_v(self):
        """x-coordinates for V nodes on an Arakawa C-grid"""
        return (
            self.extent[0]
            + self.spacing[0] * np.arange(self.shape[1])
            + self.spacing[0] / 2.0
        )

    @property
    def y_v(self):
        """y-coordinates for V nodes on an Arakawa C-grid"""
        return self.extent[2] + self.spacing[1] * np.arange(self.shape[0])

    @property
    def _nodes(self) -> dict:
        """
        Arakawa C-grid nodes in grid coordinates
        """
        z = dict(x=self.x_z, y=self.y_z)
        u = dict(x=self.x_u, y=self.y_u)
        v = dict(x=self.x_v, y=self.y_v)
        # return the zeta, u and v node coordinates
        return dict(z=z, u=u, v=v)

    @property
    def coords(self) -> dict:
        """
        Coordinates of the zeta, u and v nodes as DataArrays
        """
        coord = dict()
        attrs = dict(units=self.axis_units)
        for node, val in self._nodes.items():
            coord[node] = dict(
                x=xr.DataArray(val["x"], dims="x", attrs=attrs),
                y=xr.DataArray(val["y"], dims="y", attrs=attrs),
            )
        # return the coordinates of the zeta, u and v nodes
        return coord

    @reify
    def _metrics(self) -> dict:
        r"""Arakawa C-grid step sizes (m) and areas (m\ :sup:`2`)"""
        metrics = dict(z={}, u={}, v={})
        for key, val in self._nodes.items():
            # step sizes at zeta, u and v nodes
            dx, dy = self.get_step_size(val["x"], val["y"])
            metrics[key]["dx"] = dx.flatten()
            metrics[key]["dy"] = dy.flatten()
            # calculate areas
            metrics[key]["area"] = (dx * dy).flatten()
        return metrics

    @reify
    def _colatitudes(self) -> dict:
        """Colatitudes of the zeta, u and v nodes (radians)"""
        th = dict()
        for key, val in self._nodes.items():
            # calculate grid cell latitudes
            _, latitude = self.get_latlon(val["x"], val["y"])
            # convert to colatitudes in radians
            th[key] = np.radians(90.0 - latitude).flatten()
        return th

    def __validate__(self):
        """Check if class inputs are appropriate"""
        assert isinstance(self.extent, (list, tuple, np.ndarray))
        assert len(self.extent) == 4
        assert isinstance(self.spacing, (list, tuple, np.ndarray))
        assert len(self.spacing) == 2
        assert isinstance(self.crs, pyproj.CRS)
        assert isinstance(self.a_axis, (int, float))
        assert isinstance(self.flat, (int, float))
        assert isinstance(self.GM, (int, float))
        assert isinstance(self.Omega, (int, float))
        assert isinstance(self.assume_spherical, bool)
        assert isinstance(self.dry_height, (int, float))
        assert self.dry_height >= 0.0

    def __str__(self):
        """String representation of the ``doodson.CGrid`` object"""
        properties = ["doodson.CGrid"]
        properties.append(f"    crs: {self.crs.name}")
        extent = ", ".join(map(str, self.extent))
        properties.append(f"    extent: {extent}")
        spacing = ", ".join(map(str, self.spacing))
        properties.append(f"    spacing: {spacing}")
        shape = ", ".join(map(str, self.shape))
        properties.append(f"    shape: {shape}")
        return "\n".join(properties)

    def __repr__(self):
        """Representation of the ``doodson.CGrid`` object"""
        return self.__str__()

    def __getitem__(self, key):
        return getattr(self, key)

    def __setitem__(self, key, value):
        setattr(self, key, value)


class BaseModel:
    r"""
    Base class for using hydrodynamic modeling with the shallow water
    equations :cite:p:`Egbert:2002ge,Primeau:2007ie,Robertson:1998kf`

    Parameters
    ----------
    grid: doodson.CGrid
        Finite difference grid with bathymetry
    constituents: list, default []
        Tidal constituent IDs
    corrections: str, default 'OTIS'
        Use astronomical calculations from OTIS, FES or GOT models
    beta: float, default 0.10
        scaling factor for load tides and self attraction effects
    sal: dict, xr.Dataset or NoneType, default None
        complex self-attraction and loading (SAL) elevations at zeta nodes
    bottom_drag: str, default "linear"
        method for applying the bottom drag term

        - ``'linear'``: linear drag

        Quadratic bottom drag is only available when time stepping
        with :py:class:`doodson.ForwardModel`
    c_drag: float or np.ndarray, default 0.003
        non-dimensional quadratic bottom drag coefficient
        :cite:p:`Bowden:1952jm`
    u_rms: float, default 1.0
        characteristic velocity for linearizing the bottom drag (m/s)
    kappa: np.ndarray or NoneType, default None
        linear drag coefficient at zeta nodes (1/s)

        Default is ``c_drag*u_rms/H``
    nu: float, default 100.0
        horizontal eddy viscosity (m\ :sup:`2`/s)
    min_depth: float, default 1.0
        minimum water column thickness for valid nodes (m)
    coriolis: str or None, default "full"
        treatment of Coriolis effects

        - None: exclude Coriolis effects
        - "f-plane": include with the f-plane approximation
        - "beta-plane": include with the |beta|-plane approximation
        - "full": full variability of Coriolis effects
    lat_0: float or NoneType, default None
        reference latitude for Coriolis approximations (degrees)

        Default is the mean latitude of the (wet) zeta nodes
    astronomical: bool, default True
        include the astronomical tide generating force
    ob: np.ndarray or NoneType, default None
        open boundary mask at zeta nodes
    boundary_condition: str, default "clamped"
        condition at the open boundary nodes

        - ``'clamped'``: prescribed elevations
        - ``'radiative'``: radiation condition with external elevations

        .. warning::
            Radiative boundaries are experimental. The external transports
            are taken as zero, which can lead to large errors where they
            are significant (see :ref:`limitations-boundaries`)
    dt: float, default 30.0
        time step in seconds
    """

    _boundary_schemes = ("clamped", "radiative")
    _bottom_drag_schemes = ("linear",)
    _coriolis_schemes = ("f-plane", "beta-plane", "full")
    _integration_schemes = ()
    _advection_schemes = ()

    def __init__(self, grid: CGrid, constituents: list = [], **kwargs):
        # set initial attributes
        # set the finite difference Arakawa c-grid
        if not isinstance(grid, CGrid):
            raise TypeError("grid must be a doodson.CGrid instance")
        if not hasattr(grid, "hz"):
            raise ValueError("Grid bathymetry has not been set")
        self.grid = grid
        # set the tidal constituents
        if isinstance(constituents, str):
            constituents = [constituents]
        assert isinstance(constituents, (list, tuple, np.ndarray))
        self.constituents = list(constituents)
        # convention for astronomical arguments and nodal corrections
        self.corrections = kwargs.get("corrections", "OTIS")
        # model parameters and constants
        # load tide and self attraction scaling factor
        self.beta = 0.10
        # treatment of bottom drag
        self.bottom_drag = "linear"
        # non-dimensional quadratic bottom drag coefficient
        # ranges from 0.0025 to 0.003 [Bowden and Fairbairn, 1952]
        self.c_drag = 0.003
        # characteristic velocity for linearized bottom drag [m/s]
        self.u_rms = 1.0
        # linear drag coefficient [1/s]
        self.kappa = None
        # eddy viscosity [m^2/s]
        self.nu = 100.0
        # minimum water column thickness (m)
        self.min_depth = 1.0
        # treatment of Coriolis effects
        self.coriolis = "full"
        # reference latitude for Coriolis approximations
        self.lat_0 = None
        # include astronomical forcing
        self.astronomical = True
        # open boundary condition
        self.boundary_condition = "clamped"
        # time step
        self.dt = 30.0
        # set optional fields or redefine constants
        for key, val in kwargs.items():
            setattr(self, key, val)
        # parse the self-attraction and loading elevations
        self.sal = self._self_attraction_loading(kwargs.get("sal"))
        # SAL elevations replace the beta scaling unless set explicitly
        if self.has_sal and ("beta" not in kwargs):
            self.beta = 0.0
        # set default open boundary mask
        ob = kwargs.get("ob")
        if ob is None:
            ob = np.zeros(self.shape, dtype=bool)
        # fix open boundary mask with grid elevation mask
        ob = self.grid._organize(ob, "Open boundary mask", bool)
        self.ob = ob & self.grid.mask_z.astype(bool)
        # validate inputs
        self.__validate__()

    # PURPOSE: load constituent parameters
    def constituent_parameters(self, c: str, **kwargs):
        """
        Loads parameters for a given tidal constituent
        :cite:p:`Egbert:2002ge,Ray:2014fu,Ray:2017jx`

        Parameters
        ----------
        c: str
            tidal constituent ID
        kwargs: dict
            Keyword arguments for called functions

        Returns
        -------
        amplitude: float
            amplitude of equilibrium tide for tidal constituent (meters)
        phase: float
            phase of tidal constituent (radians)
        omega: float
            angular frequency of constituent (radians)
        alpha: float
            tilt factor of tidal constituent
        species: float
            spherical harmonic dependence of quadrupole potential
        """
        # set default keyword arguments
        kwargs.setdefault("corrections", self.corrections)
        # will update amplitude if using different corrections or unavailable
        amplitude = 0
        # default to using parametrized tables
        if kwargs["corrections"] in ("OTIS", "ATLAS", "TMD3", "netcdf"):
            # equilibrium amplitude from table
            amp, ph, omega, alpha, species = (
                pyTMD.constituents._constituent_parameters(c)
            )
            # convert from the TMD latitude functions to associated
            # Legendre functions (with the Condon-Shortley phase)
            scale_factors = np.array([-1.0, -2.0 / 3.0, 1.0 / 3.0])
            amplitude = amp * scale_factors[species] if (species <= 2) else 0.0
        # if using a different set of corrections or a constituent
        # that is not available in the parametrized table
        if amplitude == 0:
            # Doodson coefficients for the constituent
            coef = pyTMD.constituents.coefficients_table([c], **kwargs)
            # spherical harmonic degree and order
            species = int(coef[0, 0])
            degree = 2 if (species <= 2) else int(species)
            # equilibrium amplitude from Cartwright-Tayler-Edden tables
            Hs1 = _equilibrium_amplitude(degree, coef[:, 0])
            # Schmidt semi-normalization and degree-dependent normalization
            norm = pyTMD.math._legendre_norm(degree, species)
            dfactor = np.sqrt((2.0 * degree + 1.0) / (4.0 * np.pi))
            # variable for multiples of 90 degrees (Ray technical note 2017)
            # full expansion of Equilibrium Tide includes some negative cosine
            # terms and some sine terms (Pugh and Woodworth, 2014)
            k = -1.0 * np.mod(degree + species, 2)
            cs = np.cos(np.radians(90.0) * (coef[6, 0] - k))
            sign = np.rint(cs)
            # convert to the convention of the astronomical arguments
            # (phase constants) and the associated Legendre functions
            amplitude = norm * dfactor * sign * Hs1
            # angular frequency from the Doodson coefficients
            (omega,) = pyTMD.constituents.frequency([c], **kwargs)
            # no time dependence of astronomical forcing
            ph = 0.0
            # body tide Love numbers for degree
            if degree == 2:
                hl, kl, ll = pyTMD.earth.love_numbers(omega)
            else:
                hl, kl, ll = pyTMD.earth.degree_love_numbers(degree)
            # tilt factor: response with respect to the solid earth
            alpha = 1.0 + kl - hl
        return (amplitude, ph, omega, alpha, species)

    # PURPOSE: calculate the astronomical tide generating potential
    # converted to an equilibrium tide elevation
    def generating_potential(self, c: str):
        """
        Computes the astronomical tide generating potential for a tidal
        constituent converted to an equilibrium tide elevation

        Parameters
        ----------
        c: str
            tidal constituent ID

        Returns
        -------
        zeta: np.ndarray
            complex equilibrium tide elevation at zeta nodes (m)
        """
        # longitudes and latitudes for zeta nodes
        lon_z, lat_z = self.grid.get_latlon(self.grid.x_z, self.grid.y_z)
        # longitudes and colatitudes for zeta nodes in radians
        lmda_z = np.radians(lon_z)
        th_z = np.radians(90.0 - lat_z)

        # load parameters for each constituent
        amp, ph, omega, alpha, species = self.constituent_parameters(c)
        # no time dependence of astronomical forcing
        ph = 0.0

        # calculate associated Legendre polynomials
        if species in (0, 1, 2):
            # degree-2 constituents
            Plm = pyTMD.math._assoc_legendre(2, species, np.cos(th_z))
        elif np.abs(amp) > 0.0:
            # higher degree potential
            degree = int(species)
            Plm = pyTMD.math._assoc_legendre(degree, species, np.cos(th_z))
        else:
            # no potential (e.g. overtides)
            Plm = np.zeros_like(th_z)
        # calculate potential for constituent
        zeta = alpha * amp * Plm * np.exp(1j * lmda_z * species + 1j * ph)
        # return the generating potential
        return zeta

    def d0(self, M: np.ndarray):
        """Converts a vector or matrix to a sparse diagonal matrix

        Parameters
        ----------
        M: np.ndarray
            input field to be converted
        """
        M = np.ravel(M)
        return scipy.sparse.diags_array(
            M, offsets=0, shape=(M.size, M.size), dtype=None
        )

    @staticmethod
    def _inverse(x: np.ndarray):
        """Calculate the inverse of an array replacing invalid values"""
        with np.errstate(divide="ignore", invalid="ignore"):
            y = 1.0 / x
        return np.where(np.isfinite(y), y, 0.0)

    @reify
    def _shifts(self) -> dict:
        """Sparse shift operators for neighboring zeta cells"""
        Ix = scipy.sparse.eye_array(self.nx, format="csr")
        Iy = scipy.sparse.eye_array(self.ny, format="csr")
        # boundary conditions for the x directions
        if self.grid.is_global:
            # periodic boundaries
            iix = np.arange(self.nx)
            iie = Ix[np.roll(iix, -1), :]
            iiw = Ix[np.roll(iix, 1), :]
        else:
            # closed boundaries
            iie = scipy.sparse.eye_array(self.nx, k=1)
            iiw = scipy.sparse.eye_array(self.nx, k=-1)
        # closed boundaries for the y directions
        iin = scipy.sparse.eye_array(self.ny, k=1)
        iis = scipy.sparse.eye_array(self.ny, k=-1)
        # full shift operators
        shifts = {}
        shifts["E"] = scipy.sparse.kron(Iy, iie, format="csr")
        shifts["W"] = scipy.sparse.kron(Iy, iiw, format="csr")
        shifts["N"] = scipy.sparse.kron(iin, Ix, format="csr")
        shifts["S"] = scipy.sparse.kron(iis, Ix, format="csr")
        return shifts

    @reify
    def _identity(self):
        """Sparse identity matrix"""
        return scipy.sparse.eye_array(self.size, format="csr")

    @reify
    def _operators(self) -> dict:
        """Finite difference operators on the full grid"""
        # get shift operators and identity matrix
        S = self._shifts
        I = self._identity
        # get grid metrics (step size and area)
        m = self.grid._metrics
        # output finite difference operators
        ops = {}
        # gradient of zeta at u nodes (western faces)
        ops["Gx"] = self.d0(self._inverse(m["u"]["dx"])) @ (I - S["W"])
        # gradient of zeta at v nodes (southern faces)
        ops["Gy"] = self.d0(self._inverse(m["v"]["dy"])) @ (I - S["S"])
        # divergence of transports at zeta nodes (finite volume)
        inv_area = self.d0(self._inverse(m["z"]["area"]))
        ops["Dx"] = inv_area @ (S["E"] - I) @ self.d0(m["u"]["dy"])
        ops["Dy"] = inv_area @ (S["N"] - I) @ self.d0(m["v"]["dx"])
        # averaging operator for calculating V at u nodes
        ops["Avu"] = 0.25 * (I + S["W"] + S["N"] + S["N"] @ S["W"])
        # averaging operator for calculating U at v nodes
        ops["Auv"] = 0.25 * (I + S["E"] + S["S"] + S["S"] @ S["E"])
        # stencil operator for second derivatives
        S2x = S["E"] + S["W"] - 2.0 * I
        S2y = S["N"] + S["S"] - 2.0 * I
        # laplacian operators for the u and v nodes
        ops["Lu"] = (
            self.d0(self._inverse(m["u"]["dx"] ** 2)) @ S2x
            + self.d0(self._inverse(m["u"]["dy"] ** 2)) @ S2y
        )
        ops["Lv"] = (
            self.d0(self._inverse(m["v"]["dx"] ** 2)) @ S2x
            + self.d0(self._inverse(m["v"]["dy"] ** 2)) @ S2y
        )
        return ops

    @property
    def H(self) -> np.ndarray:
        """Water column thickness at zeta nodes (m)"""
        return self.grid.mask_z * np.maximum(self.grid.hz, self.min_depth)

    @property
    def Hu(self) -> np.ndarray:
        """Water column thickness at u nodes (m)"""
        return self.grid.mask_u * np.maximum(self.grid.hu, self.min_depth)

    @property
    def Hv(self) -> np.ndarray:
        """Water column thickness at v nodes (m)"""
        return self.grid.mask_v * np.maximum(self.grid.hv, self.min_depth)

    def omega(self, c: str) -> float:
        """Angular frequency of a constituent (radians/s)"""
        amp, ph, omega, alpha, species = self.constituent_parameters(c)
        return omega

    def f(self, node: str = "z") -> np.ndarray:
        """Coriolis parameter at the nodes (1/s)"""
        theta = self.grid._colatitudes[node]
        if self.coriolis is None:
            return np.zeros_like(theta)
        elif self.coriolis.lower() == "full":
            # full variability of the Coriolis parameter
            return self._f(theta)
        elif self.coriolis.lower() == "beta-plane":
            # beta-plane approximation
            y = self.grid.rad_e * (self._theta_0 - theta)
            return self._f(self._theta_0) + y * self._rossby(self._theta_0)
        elif self.coriolis.lower() == "f-plane":
            # f-plane approximation
            return self._f(self._theta_0) * np.ones_like(theta)
        else:
            raise ValueError(f"Unknown Coriolis approximation: {self.coriolis}")

    @property
    def _theta_0(self) -> float:
        """Reference colatitude for Coriolis approximations (radians)"""
        if self.lat_0 is not None:
            return np.radians(90.0 - self.lat_0)
        # mean colatitude of the valid zeta nodes
        theta = self.grid._colatitudes["z"]
        mask = self.grid.mask_z.flatten().astype(bool)
        return np.mean(theta[mask]) if np.any(mask) else np.mean(theta)

    def _f(self, theta: float | np.ndarray):
        """Coriolis parameter at colatitudes

        Parameters
        ----------
        theta: float or np.ndarray
            Colatitude (radians)
        """
        return 2.0 * self.grid.Omega * np.cos(theta)

    def _rossby(self, theta: float | np.ndarray):
        r"""Rossby (\ |beta|\) parameter at colatitudes

        .. |beta|    unicode:: U+03B2 .. GREEK SMALL LETTER BETA

        Parameters
        ----------
        theta: float or np.ndarray
            Colatitude (radians)
        """
        return 2.0 * self.grid.Omega * np.sin(theta) / self.grid.rad_e

    def _gravity(self, node: str = "z") -> np.ndarray:
        r"""Normal gravity at the nodes (m/s\ :sup:`2`)"""
        theta = self.grid._colatitudes[node]
        return self.grid._ellipsoid.gamma_0(theta)

    def _self_attraction_loading(self, sal) -> dict:
        """
        Validate the self-attraction and loading elevations

        Parameters
        ----------
        sal: dict, xr.Dataset or NoneType
            complex SAL elevations at zeta nodes for each constituent

        Returns
        -------
        parsed: dict
            complex SAL elevations as flattened arrays
        """
        # output parsed self-attraction and loading effects
        parsed = {}
        if sal is None:
            return parsed
        # for each constituent
        for c in self.constituents:
            # check that constituent is available
            if c not in sal:
                raise KeyError(f"SAL missing for constituent {c}")
            # enforce dimension order and check against the grid
            name = f"{c} SAL elevations"
            val = self.grid._organize(sal[c], name, dtype=np.complex128)
            # replace invalid values (e.g. land)
            val = np.where(np.isfinite(val), val, 0.0)
            parsed[str(c).lower()] = val.flatten()
        # return the SAL elevations
        return parsed

    def _linear_drag(self) -> tuple:
        """Linear drag coefficients at u and v nodes (1/s)"""
        if self.kappa is None:
            # drag linearized with a characteristic velocity
            c_drag = np.broadcast_to(self.c_drag, self.shape)
            kappa = c_drag * self.u_rms * self._inverse(self.H)
        else:
            kappa = np.broadcast_to(self.kappa, self.shape)
        kappa = np.where(self.grid.mask_z, kappa, 0.0)
        # average the drag coefficients to u and v nodes
        ku = self.grid.mask_u * 0.5 * (kappa + self.grid._west(kappa))
        kv = self.grid.mask_v * 0.5 * (kappa + self.grid._south(kappa))
        return ku.flatten(), kv.flatten()

    def _quadratic_drag(self) -> tuple:
        """Quadratic drag coefficients at u and v nodes"""
        c_drag = np.broadcast_to(self.c_drag, self.shape)
        c_drag = np.where(self.grid.mask_z, c_drag, 0.0)
        # average the drag coefficients to u and v nodes
        cu = self.grid.mask_u * 0.5 * (c_drag + self.grid._west(c_drag))
        cv = self.grid.mask_v * 0.5 * (c_drag + self.grid._south(c_drag))
        return cu.flatten(), cv.flatten()

    def _linear_operators(self):
        """
        Create the operator for the linearized shallow water equations
        :cite:p:`Primeau:2007ie`

        Returns
        -------
        L: scipy.sparse.csr_array
            operator for the complete state vector where
            ``ds/dt + L s = F``
        """
        ops = self._operators
        n = self.size
        # Coriolis parameters at each node
        f_u = self.f("u")
        f_v = self.f("v")
        # masks for u and v nodes
        mu = self.d0(self.grid.mask_u)
        mv = self.d0(self.grid.mask_v)
        # energy conserving Coriolis operators for transports
        # weighted to be antisymmetric in terms of kinetic energy
        m = self.grid._metrics
        w_u = np.sqrt(m["u"]["area"] * self._inverse(self.Hu.flatten()))
        w_v = np.sqrt(m["v"]["area"] * self._inverse(self.Hv.flatten()))
        Buv = 0.5 * (self.d0(f_u) @ ops["Avu"] + ops["Avu"] @ self.d0(f_v))
        Cuv = -(self.d0(self._inverse(w_u)) @ Buv @ self.d0(w_v))
        Cvu = self.d0(self._inverse(w_v)) @ Buv.T @ self.d0(w_u)
        # linear drag and viscous terms
        if self.bottom_drag.lower() == "linear":
            ku, kv = self._linear_drag()
        else:
            ku, kv = np.zeros(n), np.zeros(n)
        Kuu = self.d0(ku) - self.nu * ops["Lu"]
        Kvv = self.d0(kv) - self.nu * ops["Lv"]
        # pressure gradient terms with gravity at zeta nodes within
        # the gradients to conserve energy with spatially varying gravity
        gz = self.d0((1.0 - self.beta) * self._gravity("z"))
        Puz = self.d0(self.Hu.flatten()) @ ops["Gx"] @ gz
        Pvz = self.d0(self.Hv.flatten()) @ ops["Gy"] @ gz
        # radiation through open faces of the boundary nodes
        Rzz = self.d0(self._radiation) if self.has_radiative else None
        # operator for the linear shallow water model dynamics
        # with viscous terms and coriolis effects
        #     __u__ __v__ __z__
        #  u |_____|_____|_____|
        #  v |_____|_____|_____|
        #  z |_____|_____|_____|
        L = scipy.sparse.block_array(
            [
                [mu @ Kuu @ mu, mu @ Cuv @ mv, mu @ Puz],
                [mv @ Cvu @ mu, mv @ Kvv @ mv, mv @ Pvz],
                [ops["Dx"] @ mu, ops["Dy"] @ mv, Rzz],
            ],
            format="csr",
        )
        return L

    @reify
    def _open_faces(self) -> np.ndarray:
        r"""
        Lengths of the open faces of the boundary nodes divided by the
        areas of the boundary cells (m\ :sup:`-1`)

        Find sides of open boundary nodes that are on the edges of the grid

        Nodes at the corners of the grid are only open on the sides that
        are shared with neighboring open boundary nodes (unless isolated)
        """
        ob = self.ob.astype(bool)
        m = self.grid._metrics["z"]
        # open boundary nodes with neighbors along a row or a column
        along_x = self.grid._west(ob, False) | self.grid._east(ob, False)
        along_y = self.grid._south(ob, False) | self.grid._north(ob, False)
        isolated = np.logical_not(along_x | along_y)
        # corners are only open on the edges the boundary runs along
        non_corner = np.ones(self.shape, dtype=bool)
        if not self.grid.is_global:
            non_corner[0, 0] = False
            non_corner[0, -1] = False
            non_corner[-1, 0] = False
            non_corner[-1, -1] = False
        # open boundary cells for each direction
        open_sn = ob & (non_corner | along_x | isolated)
        open_we = ob & (non_corner | along_y | isolated)
        # southern and northern faces on the first and last rows
        sn = np.zeros(self.shape)
        sn[0, :] = 1.0
        sn[-1, :] = 1.0
        # western and eastern faces on the first and last columns
        we = np.zeros(self.shape)
        if not self.grid.is_global:
            we[:, 0] = 1.0
            we[:, -1] = 1.0
        # lengths of the open faces divided by the cell areas
        faces = (sn * open_sn).flatten() * m["dx"]
        faces += (we * open_we).flatten() * m["dy"]
        return faces * self._inverse(m["area"])

    @property
    def _radiation(self) -> np.ndarray:
        r"""
        Rates of the radiation condition at zeta nodes
        (s\ :sup:`-1`)

        .. math::
            \gamma = \frac{c\,\ell}{A}, \qquad c = \sqrt{(1-\beta)gH}
        """
        # squared gravity wave speed at zeta nodes (consistent with the
        # pressure gradient terms using gravity at zeta nodes)
        g = (1.0 - self.beta) * self._gravity("z").flatten()
        c = np.sqrt(g * self.H.flatten())
        return c * self._open_faces

    @reify
    def _nonlinear_operators(self) -> dict:
        """
        Create operators for the nonlinear terms :cite:p:`Primeau:2007ie`
        """
        ops = self._operators
        S = self._shifts
        I = self._identity
        m = self.grid._metrics
        # node masks
        mask_z = self.grid.mask_z.flatten()
        mask_u = self.grid.mask_u.flatten()
        mask_v = self.grid.mask_v.flatten()
        mu, mv = self.d0(mask_u), self.d0(mask_v)
        nl = {}
        # average elevations from zeta nodes to u and v nodes
        nl["Azu"] = (mu @ (0.5 * (I + S["W"]))).tocsr()
        nl["Azv"] = (mv @ (0.5 * (I + S["S"]))).tocsr()
        # gradients of zeta-node fields at u and v nodes
        nl["Gx"] = (mu @ ops["Gx"]).tocsr()
        nl["Gy"] = (mv @ ops["Gy"]).tocsr()
        # average transports from u and v nodes to zeta nodes
        # (using only the interior faces of open boundary cells)
        wu = np.full(self.size, 0.5)
        wv = np.full(self.size, 0.5)
        if self.has_ob:
            nu = (I + S["E"]) @ mask_u.astype(np.float64)
            nv = (I + S["N"]) @ mask_v.astype(np.float64)
            wu[self._iob] = self._inverse(nu[self._iob])
            wv[self._iob] = self._inverse(nv[self._iob])
        nl["Auz"] = (self.d0(wu) @ (I + S["E"]) @ mu).tocsr()
        nl["Avz"] = (self.d0(wv) @ (I + S["N"]) @ mv).tocsr()
        # average transports to the southwestern corner of each cell
        nl["Auc"] = (0.5 * (I + S["S"]) @ mu).tocsr()
        nl["Avc"] = (0.5 * (I + S["W"]) @ mv).tocsr()
        # water column thickness at corners (average of wet cells)
        Ac = I + S["W"] + S["S"] + S["S"] @ S["W"]
        count = Ac @ mask_z.astype(np.float64)
        nl["Azc"] = (self.d0(self._inverse(count)) @ Ac).tocsr()
        nl["Hc"] = nl["Azc"] @ self.H.flatten()
        # derivatives of corner fields at u (y) and v (x) nodes
        idy = self.d0(self._inverse(m["u"]["dy"]))
        idx = self.d0(self._inverse(m["v"]["dx"]))
        nl["Dcu"] = (mu @ idy @ (S["N"] - I)).tocsr()
        nl["Dcv"] = (mv @ idx @ (S["E"] - I)).tocsr()
        # transports at u and v nodes for the drag magnitudes
        nl["Avu"] = (mu @ ops["Avu"] @ mv).tocsr()
        nl["Auv"] = (mv @ ops["Auv"] @ mu).tocsr()
        # quadratic drag coefficients at u and v nodes
        nl["cu"], nl["cv"] = self._quadratic_drag()
        # gravity at zeta nodes (pressure gradients and forcing)
        nl["g0"] = self._gravity("z").flatten()
        nl["gz"] = (1.0 - self.beta) * nl["g0"]
        # second differences of velocities for upstream-biased advection
        S2x = S["E"] + S["W"] - 2.0 * I
        S2y = S["N"] + S["S"] - 2.0 * I
        fu = mask_u.astype(np.float64)
        fv = mask_v.astype(np.float64)
        Cxu = self.d0(fu * (S["E"] @ fu) * (S["W"] @ fu)) @ S2x @ mu
        Cyu = self.d0(fu * (S["N"] @ fu) * (S["S"] @ fu)) @ S2y @ mu
        Cxv = self.d0(fv * (S["E"] @ fv) * (S["W"] @ fv)) @ S2x @ mv
        Cyv = self.d0(fv * (S["N"] @ fv) * (S["S"] @ fv)) @ S2y @ mv
        # curvatures at the upstream node of each advective flux
        # x-fluxes of U at zeta nodes (between u nodes i and i+1)
        nl["Czu+"] = Cxu.tocsr()
        nl["Czu-"] = (S["E"] @ Cxu).tocsr()
        # y-fluxes of V at zeta nodes (between v nodes j and j+1)
        nl["Czv+"] = Cyv.tocsr()
        nl["Czv-"] = (S["N"] @ Cyv).tocsr()
        # y-fluxes of U at cell corners (between u nodes j-1 and j)
        nl["Ccu+"] = (S["S"] @ Cyu).tocsr()
        nl["Ccu-"] = Cyu.tocsr()
        # x-fluxes of V at cell corners (between v nodes i-1 and i)
        nl["Ccv+"] = (S["W"] @ Cxv).tocsr()
        nl["Ccv-"] = Cxv.tocsr()
        # vector-invariant advection: relative vorticity at cell corners
        # (circulation around the corners with no-slip at the coasts)
        idy_u = self.d0(self._inverse(m["u"]["dy"]))
        idx_v = self.d0(self._inverse(m["v"]["dx"]))
        nl["Vcu"] = (idy_u @ (I - S["S"]) @ mu).tocsr()
        nl["Vcv"] = (idx_v @ (I - S["W"]) @ mv).tocsr()
        # averages from corners to u and v nodes (transposes of the
        # averages to corners for energy conservation)
        nl["Acu"] = nl["Auc"].T.tocsr()
        nl["Acv"] = nl["Avc"].T.tocsr()
        # areas at cell corners and inverse areas at u and v nodes
        nl["Ac"] = nl["Azc"] @ m["z"]["area"]
        nl["iAu"] = mask_u * self._inverse(m["u"]["area"])
        nl["iAv"] = mask_v * self._inverse(m["v"]["area"])
        # divergence of the transports at zeta nodes
        nl["Dzu"] = (ops["Dx"] @ mu).tocsr()
        nl["Dzv"] = (ops["Dy"] @ mv).tocsr()
        # area-weighted averages from zeta nodes to u and v nodes
        # (transposes of the averages for the kinetic energy)
        Az = self.d0(m["z"]["area"])
        nl["Wzu"] = (self.d0(nl["iAu"]) @ nl["Auz"].T @ Az).tocsr()
        nl["Wzv"] = (self.d0(nl["iAv"]) @ nl["Avz"].T @ Az).tocsr()
        # v nodes coupled to each u node through the vorticity fluxes
        # (sharing the southern or northern end corner of the u node)
        # and their transposes (u nodes coupled to each v node)
        P = [I, S["N"], S["W"], S["N"] @ S["W"]]
        nl["Pvu"] = [(mu @ p @ mv).tocsr() for p in P]
        nl["Puv"] = [p.T.tocsr() for p in nl["Pvu"]]
        return nl

    @staticmethod
    def _upstream(
        Q: np.ndarray,
        velocity: np.ndarray,
        positive: np.ndarray,
        negative: np.ndarray,
        gamma: float,
    ) -> np.ndarray:
        """
        Upstream-biased interpolation of a transported quantity to the
        faces of the advective fluxes :cite:p:`Shchepetkin:2005eh`

        Parameters
        ----------
        Q: np.ndarray
            centered interpolation of the transported quantity
        velocity: np.ndarray
            advecting velocity at the faces
        positive: np.ndarray
            curvature at the upstream node for positive velocities
        negative: np.ndarray
            curvature at the upstream node for negative velocities
        gamma: float
            coefficient of the upstream curvature
        """
        return Q - gamma * np.where(velocity >= 0.0, positive, negative)

    def _total_depth(self, z: np.ndarray, node: str = "z") -> np.ndarray:
        """
        Total water column thickness :math:`D = H + \\zeta` at the
        nodes, limited to the minimum depth at valid nodes

        Parameters
        ----------
        z: np.ndarray
            real elevations at zeta nodes (m)
        node: str, default "z"
            node type (``'z'``, ``'u'``, ``'v'`` or ``'c'`` for corners)
        """
        nl = self._nonlinear_operators
        if node == "z":
            H = self.H.flatten()
            D = H + z
        elif node == "u":
            H = self.Hu.flatten()
            D = H + nl["Azu"] @ z
        elif node == "v":
            H = self.Hv.flatten()
            D = H + nl["Azv"] @ z
        elif node == "c":
            # average of the total depths of the wet cells
            return nl["Azc"] @ self._total_depth(z, node="z")
        else:
            raise ValueError(f"Unknown node type: {node}")
        return np.maximum(D, self.min_depth) * (H > 0)

    def _wet_depth(
        self, z: np.ndarray, node: str = "z", floor: float = 0.0
    ) -> np.ndarray:
        """
        Total water column thickness :math:`D = h + \\zeta` at the
        nodes using the unclamped bathymetry :math:`h` (which can be
        negative for cells that can be wetted), limited to a floor

        Parameters
        ----------
        z: np.ndarray
            real elevations at zeta nodes (m)
        node: str, default "z"
            node type (``'z'``, ``'u'`` or ``'v'``)
        floor: float, default 0.0
            minimum total depth (m)
        """
        nl = self._nonlinear_operators
        if node == "z":
            mask = self.grid.mask_z.flatten()
            D = self.grid.hz.flatten() + z
        elif node == "u":
            mask = self.grid.mask_u.flatten()
            D = self.grid.hu.flatten() + nl["Azu"] @ z
        elif node == "v":
            mask = self.grid.mask_v.flatten()
            D = self.grid.hv.flatten() + nl["Azv"] @ z
        else:
            raise ValueError(f"Unknown node type: {node}")
        return np.maximum(D, floor) * mask

    def _nonlinear_terms(
        self,
        state: np.ndarray,
        potential: np.ndarray | None = None,
        finite_amplitude: bool = True,
        advection: bool = True,
        drag: bool = True,
        advection_scheme: str = "C2",
        critical_depth: float | None = None,
    ) -> np.ndarray:
        r"""
        Nonlinear terms of the shallow water equations for a (real) state
        :cite:p:`Kantha:2000hh`

        .. math::
            N_U = -g\zeta\nabla\left(\zeta - \zeta_{p}\right)
            - \nabla\cdot\left(\frac{\mathbf{U}U}{D}\right)
            - \frac{c_d|\mathbf{U}|U}{D^2}

        where :math:`\zeta_{p}` is the forcing potential expressed as
        elevations (equilibrium tide and SAL), and :math:`D = H + \zeta`
        with finite amplitude terms and :math:`D = H` otherwise

        Parameters
        ----------
        state: np.ndarray
            real state vector
        potential: np.ndarray or None, default None
            real forcing potential expressed as elevations (m)
        finite_amplitude: bool, default True
            include the finite amplitude pressure gradients and
            use the total water depth in the advection and drag terms
        advection: bool, default True
            include the momentum advection terms
        drag: bool, default True
            include the quadratic drag terms
        advection_scheme: str, default "C2"
            interpolation of the advected velocities to the flux faces

            - ``'C2'``: centered second-order
            - ``'U3'``: third-order upstream-biased :cite:p:`Shchepetkin:2005eh`
            - ``'VI'``: vector-invariant :cite:p:`Sadourny:1975io`
            - ``'AH'``: vector-invariant (weighted) :cite:p:`Arakawa:1990ch`
        critical_depth: float or None, default None
            minimum total depth of wet cells for wetting and drying (m)

        Returns
        -------
        N: np.ndarray
            nonlinear tendencies of the complete state vector
        """
        nl = self._nonlinear_operators
        n = self.size
        U, V, z = state[:n], state[n : 2 * n], state[2 * n :]
        Nu, Nv = np.zeros(n), np.zeros(n)
        # verify the advection scheme is valid
        advection_scheme = str(advection_scheme).upper()
        if advection and advection_scheme not in self._advection_schemes:
            raise ValueError(f"Unknown advection scheme: {advection_scheme}")
        elif advection and advection_scheme == "AH":
            # using Arakawa-Hsu triad weighting
            weights = "triad"
            vector_invariant = True
        elif advection and advection_scheme == "VI":
            # using Sadourny corner weighting
            weights = "corner"
            vector_invariant = True
        else:
            weights = None
            vector_invariant = False
        wetting_drying = critical_depth is not None
        # total depth at u and v nodes
        if wetting_drying and (drag or advection):
            Du = self._wet_depth(z, "u", floor=critical_depth)
            Dv = self._wet_depth(z, "v", floor=critical_depth)
        elif finite_amplitude and (drag or advection):
            Du = self._total_depth(z, "u")
            Dv = self._total_depth(z, "v")
        elif drag or advection:
            Du = self.Hu.flatten()
            Dv = self.Hv.flatten()
        # differences between the total depths and the (clamped)
        # depths used in the linear pressure gradients and forcing
        if wetting_drying:
            dDu = self._wet_depth(z, "u") - self.Hu.flatten()
            dDv = self._wet_depth(z, "v") - self.Hv.flatten()
        elif finite_amplitude:
            dDu, dDv = nl["Azu"] @ z, nl["Azv"] @ z
        # finite amplitude pressure gradients: -g (D - H) grad(zeta)
        if finite_amplitude:
            Nu -= dDu * (nl["Gx"] @ (nl["gz"] * z))
            Nv -= dDv * (nl["Gy"] @ (nl["gz"] * z))
        # finite amplitude forcing: g (D - H) grad(zeta_p)
        # (consistent with the linear forcing terms)
        if finite_amplitude and potential is not None:
            Nu += dDu * (nl["Gx"] @ (nl["g0"] * potential))
            Nv += dDv * (nl["Gy"] @ (nl["g0"] * potential))
        # faces between wet cells (for wetting and drying)
        if wetting_drying and advection:
            wet = self._wet_depth(z, "z") >= critical_depth
            wet_u = nl["Azu"] @ wet.astype(np.float64) == 1.0
            wet_v = nl["Azv"] @ wet.astype(np.float64) == 1.0
        else:
            wet_u = wet_v = True
        # momentum advection in vector-invariant form
        if vector_invariant:
            # get advective tendencies of the transports at u and v nodes
            Nau, Nav = self._vector_invariant(
                U,
                V,
                z,
                Du,
                Dv,
                finite_amplitude=finite_amplitude,
                weights=weights,
            )
            Nu += wet_u * Nau
            Nv += wet_v * Nav
        # momentum advection in flux form: -div(U u)
        elif advection:
            # advecting transports at zeta nodes and cell corners
            Uz, Vz = nl["Auz"] @ U, nl["Avz"] @ V
            Uc, Vc = nl["Auc"] @ U, nl["Avc"] @ V
            # advected velocities at u and v nodes
            u = U * self._inverse(Du)
            v = V * self._inverse(Dv)
            # centered interpolation of velocities to the flux faces
            uz, vz = nl["Auz"] @ u, nl["Avz"] @ v
            uc, vc = nl["Auc"] @ u, nl["Avc"] @ v
            if advection_scheme == "U3":
                # upstream-biased interpolation (based on ROMS)
                g = 1.0 / 8.0
                uz = self._upstream(uz, Uz, nl["Czu+"] @ u, nl["Czu-"] @ u, g)
                vz = self._upstream(vz, Vz, nl["Czv+"] @ v, nl["Czv-"] @ v, g)
                uc = self._upstream(uc, Vc, nl["Ccu+"] @ u, nl["Ccu-"] @ u, g)
                vc = self._upstream(vc, Uc, nl["Ccv+"] @ v, nl["Ccv-"] @ v, g)
            # flux divergences of momentum (transports times velocities)
            Nu -= wet_u * (nl["Gx"] @ (Uz * uz) + nl["Dcu"] @ (Vc * uc))
            Nv -= wet_v * (nl["Gy"] @ (Vz * vz) + nl["Dcv"] @ (Uc * vc))
        # quadratic bottom drag: -c_d |U| U / D^2
        if drag:
            # speeds
            speed_u = np.hypot(U, nl["Avu"] @ V)
            speed_v = np.hypot(nl["Auv"] @ U, V)
            # include quadratic drag terms
            Nu -= nl["cu"] * speed_u * U * self._inverse(Du**2)
            Nv -= nl["cv"] * speed_v * V * self._inverse(Dv**2)
        return np.r_[Nu, Nv, np.zeros(n)]

    def _vector_invariant(
        self,
        U: np.ndarray,
        V: np.ndarray,
        z: np.ndarray,
        Du: np.ndarray,
        Dv: np.ndarray,
        finite_amplitude: bool = False,
        weights: str = "corner",
    ) -> tuple:
        r"""
        Momentum advection in vector-invariant form with energy-conserving
        relative vorticity fluxes :cite:p:`Sadourny:1975io,Arakawa:1990ch`

        .. math::
            N_U = D_u\left(\zeta v - \partial_x K\right)
            - u\,\nabla\cdot\mathbf{U}, \qquad
            N_V = -D_v\left(\zeta u + \partial_y K\right)
            - v\,\nabla\cdot\mathbf{U}

        where :math:`\zeta` is the relative vorticity at the cell corners
        and :math:`K = (u^2 + v^2)/2` is the kinetic energy per unit mass
        at the zeta nodes.

        Parameters
        ----------
        U: np.ndarray
            transports at u nodes (m\ :sup:`2`/s)
        V: np.ndarray
            transports at v nodes (m\ :sup:`2`/s)
        z: np.ndarray
            elevations at zeta nodes (m)
        Du: np.ndarray
            water column thickness at u nodes (m)
        Dv: np.ndarray
            water column thickness at v nodes (m)
        finite_amplitude: bool, default False
            use the total water depth at the cell corners
        weights: str, default "corner"
            method of weighting the vorticity fluxes

            - ``'corner'``: average vorticity at the corners of each node
            - ``'triad'``: weight vorticity fluxes by the three corners
              touching either node :cite:p:`Arakawa:1990ch`

        Returns
        -------
        Nu: np.ndarray
            advective tendencies of the transports at u nodes
        Nv: np.ndarray
            advective tendencies of the transports at v nodes
        """
        nl = self._nonlinear_operators
        # velocities at u and v nodes
        u = U * self._inverse(Du)
        v = V * self._inverse(Dv)
        # relative vorticity and water column thickness at cell corners
        zeta = nl["Vcv"] @ v - nl["Vcu"] @ u
        Dc = self._total_depth(z, "c") if finite_amplitude else nl["Hc"]
        # area-weighted relative vorticity divided by depth at corners
        q = nl["Ac"] * zeta * self._inverse(Dc)
        # energy-conserving vorticity fluxes
        Ux = np.zeros_like(U)
        Vx = np.zeros_like(V)
        # weight vorticity fluxes by three corners touching either node
        # or use average vorticity at corners of each node
        if weights.lower() == "triad":
            # Arakawa and Hsu (1990) triads (Equations 5.12-5.15)
            # for the pairs of u and v nodes sharing each corner
            S = self._shifts
            qN = S["N"] @ q
            qE = S["E"] @ q
            qW = S["W"] @ q
            qc = q + qN
            T = [
                qc + qE,
                qc + S["N"] @ qE,
                qc + qW,
                qc + S["N"] @ qW,
            ]
            for i, wgt in enumerate(T):
                Ux += wgt * (nl["Pvu"][i] @ V) / 12.0
                Vx += nl["Puv"][i] @ (wgt * U) / 12.0
        elif weights.lower() == "corner":
            Ux[:] = nl["Acu"] @ (q * (nl["Avc"] @ V))
            Vx[:] = nl["Acv"] @ (q * (nl["Auc"] @ U))
        else:
            raise ValueError(f"Unknown vorticity flux weights: {weights}")
        # calculate the advective tendencies
        Nu = Du * nl["iAu"] * Ux
        Nv = -Dv * nl["iAv"] * Vx
        # kinetic energy per unit mass at zeta nodes
        K = 0.5 * (nl["Auz"] @ u**2 + nl["Avz"] @ v**2)
        Nu -= Du * (nl["Gx"] @ K)
        Nv -= Dv * (nl["Gy"] @ K)
        # changes in the water column thicknesses (from the divergence
        # of the transports) converting from velocity to transport
        # tendencies: -u div(U) and -v div(U)
        div = nl["Dzu"] @ U + nl["Dzv"] @ V
        Nu -= u * (nl["Wzu"] @ div)
        Nv -= v * (nl["Wzv"] @ div)
        return Nu, Nv

    def _potential_elevation(self, c: str) -> np.ndarray:
        """
        Forcing potential for a tidal constituent expressed as elevations

        Contains the equilibrium tide and any self-attraction and loading
        effects (if prescribed)

        Parameters
        ----------
        c: str
            tidal constituent ID

        Returns
        -------
        zeta: np.ndarray
            complex potential elevations at zeta nodes (m)
        """
        zeta = np.zeros(self.size, dtype=np.complex128)
        # astronomical tide generating force
        if self.astronomical:
            zeq = self.generating_potential(c)
            zeta += zeq.flatten()
        # add prescribed self-attraction and loading elevation
        if self.has_sal:
            zeta += self.sal[c]
        return zeta

    def _forcing(self, c: str) -> np.ndarray:
        """
        Calculate the forcing for a tidal constituent using the discrete
        gradients of the equilibrium tide and self-attraction and
        loading elevations (if prescribed)

        Parameters
        ----------
        c: str
            tidal constituent ID

        Returns
        -------
        F: np.ndarray
            complex forcing for the complete state vector
        """
        ops = self._operators
        zeta = self._potential_elevation(c)
        # gravity at zeta nodes within the gradients
        # (consistent with the pressure gradient terms)
        gz = self._gravity("z").flatten()
        Fu = self.Hu.flatten() * (ops["Gx"] @ (gz * zeta))
        Fv = self.Hv.flatten() * (ops["Gy"] @ (gz * zeta))
        Fz = np.zeros(self.size, dtype=np.complex128)
        return np.r_[Fu, Fv, Fz]

    def _system(self, omega: float, L=None):
        """
        Create the frequency-domain system of equations for the valid
        (wet) nodes with open boundary conditions

        Parameters
        ----------
        omega: float
            angular frequency (radians/s)
        L: scipy.sparse.csr_array or None, default None
            linear operator for the complete state vector

        Returns
        -------
        A: scipy.sparse.csc_array
            system of equations for the valid nodes
        """
        if L is None:
            L = self._linear_operators()
        n = 3 * self.size
        # time derivatives in the frequency domain
        I = scipy.sparse.eye_array(n, format="csr")
        A = (1j * omega * I + L)[self.imask, :][:, self.imask]
        # replace the continuity equations at open boundary nodes
        # with the prescribed elevations
        if self.has_ob and not self.has_radiative:
            A = A.tolil()
            for i in self._iob_state:
                A.rows[i] = [i]
                A.data[i] = [1.0 + 0j]
            A = A.tocsr()
        return A.tocsc()

    def _rhs(self, c: str, ob: np.ndarray | None = None) -> np.ndarray:
        """
        Create the right-hand side of the frequency-domain system

        Parameters
        ----------
        c: str
            tidal constituent ID
        ob: np.ndarray or None, default None
            complex elevations at open boundary nodes

        Returns
        -------
        b: np.ndarray
            right-hand side for the valid nodes
        """
        b = self._forcing(c)[self.imask]
        if not self.has_ob:
            return b
        # external elevations at open boundary nodes
        zb: float | np.ndarray = 0.0
        if ob is not None:
            name = f"{c} open boundary elevations"
            zb = self.grid._organize(ob, name, dtype=np.complex128)
            zb = zb.flatten()[self._iob]
        if self.has_radiative:
            # radiation of the difference from the external elevations
            b[self._iob_state] += self._radiation[self._iob] * zb
        else:
            # prescribed elevations
            b[self._iob_state] = zb
        return b

    def solve(
        self,
        c: str | list | None = None,
        ob: dict | None = None,
        currents: bool = False,
    ):
        """
        Calculate frequency-domain solutions of the linearized shallow
        water equations for tidal constituents

        The solutions use linear bottom drag, with coefficients from
        ``kappa`` or linearized from ``c_drag`` with ``u_rms``

        Parameters
        ----------
        c: str, list or None, default None
            tidal constituent ID(s)

            Default is all model constituents
        ob: dict or None, default None
            complex elevations at open boundary nodes for each constituent
        currents: bool, default False
            Add groups of eastward (``u``) and northward (``v``) currents
            at zeta nodes

        Returns
        -------
        dtree: xr.DataTree
            complex elevations and transports for each constituent
        """
        if c is None:
            c = self.constituents
        elif isinstance(c, str):
            c = [c]
        ob = {} if ob is None else ob
        L = self._linear_operators()
        states = {}
        for con in c:
            states[con] = self._solve_state(con, ob.get(con), L=L)
        return self.to_datatree(states, currents=currents)

    def _solve_state(self, c: str, ob: np.ndarray | None = None, L=None):
        """
        Solve the frequency-domain system for a single constituent

        Parameters
        ----------
        c: str
            tidal constituent ID
        ob: np.ndarray or None, default None
            complex elevations at open boundary nodes
        L: scipy.sparse.csr_array or None, default None
            linear operator for the complete state vector

        Returns
        -------
        state: np.ndarray
            complex state vector
        """
        omega = self.omega(c)
        A = self._system(omega, L=L)
        b = self._rhs(c, ob)
        return self._expand(scipy.sparse.linalg.spsolve(A, b))

    def linearized_drag(self, dtree: xr.DataTree, power: float = 1.0):
        """
        Update the linear drag coefficients using the root-mean-square
        velocities from model solutions

        Parameters
        ----------
        dtree: xr.DataTree
            complex elevations and transports for each constituent
        power: float, default 1.0
            relaxation factor for updating the drag coefficients

        Returns
        -------
        kappa: np.ndarray
            linear drag coefficients at zeta nodes (1/s)
        """
        # mean square velocities at zeta nodes
        u_var = np.zeros(self.shape)
        for c in dtree["z"].ds.data_vars:
            if c in ("bathymetry", "mask"):
                continue
            U = np.nan_to_num(dtree["U"][str(c)].values)
            V = np.nan_to_num(dtree["V"][str(c)].values)
            # average transports to zeta nodes
            mode = "wrap" if self.grid.is_global else "constant"
            Ue = np.pad(U, ((0, 0), (0, 1)), mode=mode)
            Vn = np.pad(V, ((0, 1), (0, 0)), mode="constant")
            Uz = 0.5 * (Ue[:, :-1] + Ue[:, 1:])
            Vz = 0.5 * (Vn[:-1, :] + Vn[1:, :])
            # mean square of the harmonic velocities
            u_var += (
                0.5
                * (np.abs(Uz) ** 2 + np.abs(Vz) ** 2)
                * self._inverse(self.H**2)
            )
        # RMS of velocities
        u_rms = np.sqrt(u_var)
        c_drag = np.broadcast_to(self.c_drag, self.shape)
        # calculate or update kappa
        kappa = c_drag * u_rms * self._inverse(self.H)
        # update the drag coefficients with relaxation
        if self.kappa is None:
            self.kappa = power * kappa
        else:
            self.kappa = power * kappa + (1.0 - power) * self.kappa
        return self.kappa

    def centered(self, U: np.ndarray, V: np.ndarray) -> tuple:
        """
        Average transports from the cell faces to the cell centers
        (zeta nodes)

        Parameters
        ----------
        U: np.ndarray
            transports at u nodes
        V: np.ndarray
            transports at v nodes

        Returns
        -------
        Uz: np.ndarray
            transports in the x-direction at zeta nodes
        Vz: np.ndarray
            transports in the y-direction at zeta nodes
        """
        # average transports from western/eastern and
        # southern/northern faces to zeta nodes
        Uz = 0.5 * (U + self.grid._east(U))
        Vz = 0.5 * (V + self.grid._north(V))
        # reduce to only valid (wet) cells
        wet = self.grid.mask_z.astype(bool)
        return np.where(wet, Uz, np.nan), np.where(wet, Vz, np.nan)

    def rotated(self, U, V) -> tuple:
        """
        Rotate transports to zonal (eastward) and meridional
        (northward) components at zeta nodes

        Parameters
        ----------
        U: np.ndarray
            transports at u nodes
        V: np.ndarray
            transports at v nodes

        Returns
        -------
        Ueast: np.ndarray
            zonal transports at zeta nodes
        Vnorth: np.ndarray
            meridional transports at zeta nodes
        """
        # get the centered transports
        Uz, Vz = self.centered(U, V)
        # return the centered transports
        if self.grid.is_geographic:
            return Uz, Vz
        # unit vectors of the grid axes in eastward and
        # northward components at zeta nodes
        (xe, xn) = self.grid.axis_unit_vectors["x"]
        (ye, yn) = self.grid.axis_unit_vectors["y"]
        # rotate from grid to cardinal directions (geographic)
        Ueast = Uz * xe + Vz * ye
        Vnorth = Uz * xn + Vz * yn
        return Ueast, Vnorth

    def _expand(self, s: np.ndarray) -> np.ndarray:
        """Expand a state vector at valid nodes to the full grid"""
        state = np.zeros(3 * self.size, dtype=s.dtype)
        state[self.imask] = s
        return state

    def to_datatree(self, states: dict, currents: bool = False) -> xr.DataTree:
        """
        Convert complex state vectors into an xarray DataTree

        Parameters
        ----------
        states: dict
            complex state vectors on the full grid for each constituent
        currents: bool, default False
            Append eastward (``u``) and northward (``v``) currents
            to the output DataTree

            Currents are calculated from the rotated transports divided
            by the model water depth on zeta-nodes

            The still water depth is used, so the variation of the water
            column thickness with the tide is not included

        Returns
        -------
        dtree: xr.DataTree
            complex elevations and transports (and optionally currents)
            for each constituent
        """
        n = self.size
        crs = self.grid.crs.to_wkt()
        # output groups (elevations and transports) and units
        # uppercase for transports and lowercase for currents
        groups = dict(z="z", u="U", v="V")
        units = dict(z="m", u="m/s", v="m/s", U="m**2/s", V="m**2/s")
        # offsets of each variable in the complete state vector
        offsets = dict(u=0, v=1, z=2)
        ds = {}
        # for each node type in the model (stored in invariant)
        for key, var in self._invariant.items():
            i = offsets[key]
            group = groups[key]
            ds[group] = xr.Dataset(coords=var["coords"])
            # add bathymetry and mask to group
            ds[group]["bathymetry"] = (("y", "x"), var["H"])
            ds[group]["bathymetry"].attrs["units"] = "m"
            ds[group]["mask"] = (("y", "x"), var["mask"].astype(np.int8))
            ds[group].attrs["crs"] = crs
            ds[group].attrs["group"] = group
            # add complex state vectors for each constituent to group
            for c, state in states.items():
                field = state[i * n : (i + 1) * n].reshape(self.shape)
                field = np.where(var["mask"], field, np.nan)
                ds[group][c] = (("y", "x"), field)
                ds[group][c].attrs["units"] = units[group]
        # eastward and northward currents at zeta nodes
        if currents:
            # model water depth at valid (wet) zeta nodes
            wet = self.grid.mask_z.astype(bool)
            H = np.where(wet, self.H, np.nan)
            var = self._invariant["z"]
            # create groups for eastward and northward currents
            for group in ("u", "v"):
                ds[group] = xr.Dataset(coords=var["coords"])
                # add bathymetry and mask to the currents groups
                ds[group]["bathymetry"] = (("y", "x"), var["H"])
                ds[group]["bathymetry"].attrs["units"] = "m"
                ds[group]["mask"] = (("y", "x"), var["mask"].astype(np.int8))
                ds[group].attrs["crs"] = crs
                ds[group].attrs["group"] = group
            # calculate the eastward and northward currents at zeta nodes
            for c, state in states.items():
                # transports on the full grid (zero at closed faces)
                U = state[0:n].reshape(self.shape)
                V = state[n : 2 * n].reshape(self.shape)
                Ueast, Vnorth = self.rotated(U, V)
                # add complex state vectors for constituent to each group
                ds["u"][c] = (("y", "x"), Ueast / H)
                ds["v"][c] = (("y", "x"), Vnorth / H)
                ds["u"][c].attrs["units"] = units["u"]
                ds["v"][c].attrs["units"] = units["v"]
        # model configuration for reproducibility
        ds["/"] = xr.Dataset(attrs=self.attrs)
        return xr.DataTree.from_dict(ds)

    @property
    def attrs(self) -> dict:
        """
        Model configuration attributes
        """
        # base attributes
        attributes = {}
        # tidal constituents and astronomical conventions
        attributes["constituents"] = list(map(str, self.constituents))
        attributes["corrections"] = str(self.corrections)
        attributes["astronomical"] = str(self.astronomical)
        # self-attraction and loading
        attributes["beta"] = float(self.beta)
        attributes["self_attraction_loading"] = str(self.has_sal)
        attributes["bottom_drag"] = str(self.bottom_drag)
        attributes["u_rms"] = float(self.u_rms)
        if self.kappa is not None and np.ndim(self.kappa) == 0:
            attributes["kappa"] = float(self.kappa)
        if self.c_drag is not None and np.ndim(self.c_drag) == 0:
            attributes["c_drag"] = float(self.c_drag)
        attributes["nu"] = float(self.nu)
        attributes["min_depth"] = float(self.min_depth)
        # Coriolis effects
        attributes["coriolis"] = str(self.coriolis).lower()
        if attributes["coriolis"] in ("f-plane", "beta-plane"):
            attributes["lat_0"] = float(90.0 - np.degrees(self._theta_0))
        # open boundary conditions
        attributes["open_boundary"] = str(self.has_ob)
        if self.has_ob:
            boundary_condition = self.boundary_condition.lower()
            attributes["boundary_condition"] = str(boundary_condition)
        # coordinate reference system
        attributes["crs"] = self.grid.crs.to_wkt()
        # grid parameters
        extent = np.asarray(self.grid.extent, dtype=np.float64)
        attributes["extent"] = extent.tolist()
        spacing = np.asarray(self.grid.spacing, dtype=np.float64)
        attributes["spacing"] = spacing.tolist()
        if self.grid.is_geographic:
            attributes["assume_spherical"] = str(self.grid.assume_spherical)
        # return the attributes
        return attributes

    @property
    def shape(self) -> tuple:
        """Shape of the grid"""
        return self.grid.shape

    @property
    def size(self) -> int:
        """Total number of nodes"""
        return self.grid.size

    @property
    def nx(self) -> int:
        """Number of nodes in the x-direction of the zeta grid"""
        return self.grid.nx

    @property
    def ny(self) -> int:
        """Number of nodes in the y-direction of the zeta grid"""
        return self.grid.ny

    @reify
    def imask(self) -> np.ndarray:
        """Indices of valid (wet) nodes in the complete state vector"""
        return np.flatnonzero(
            np.r_[
                self.grid._mask_nodes("u"),
                self.grid._mask_nodes("v"),
                self.grid._mask_nodes("z"),
            ]
        )

    @property
    def _invariant(self) -> dict:
        """
        Model invariant parameters
        """
        z = dict(coords=self.grid.coords["z"], mask=self.grid.mask_z, H=self.H)
        u = dict(coords=self.grid.coords["u"], mask=self.grid.mask_u, H=self.Hu)
        v = dict(coords=self.grid.coords["v"], mask=self.grid.mask_v, H=self.Hv)
        return dict(z=z, u=u, v=v)

    @reify
    def _iob(self) -> np.ndarray:
        """Indices of open boundary nodes on the zeta grid"""
        return np.flatnonzero(self.ob)

    @reify
    def _iob_state(self) -> np.ndarray:
        """Indices of open boundary nodes in the reduced state vector"""
        return np.searchsorted(self.imask, 2 * self.size + self._iob)

    @property
    def has_ob(self) -> bool:
        """Defines if the model has open boundary conditions"""
        return bool(np.any(self.ob))

    @property
    def has_radiative(self) -> bool:
        """Defines if the model has radiative open boundary conditions"""
        return self.has_ob and (self.boundary_condition.lower() == "radiative")

    @property
    def has_sal(self) -> bool:
        """Defines if self-attraction and loading elevations are prescribed"""
        return bool(self.sal)

    def __validate__(self):
        """Check if class inputs are appropriate"""
        NoneType = type(None)
        assert isinstance(self.beta, (int, float))
        assert isinstance(self.sal, dict)
        assert isinstance(self.bottom_drag, str)
        assert self.bottom_drag.lower() in self._bottom_drag_schemes
        assert isinstance(self.c_drag, (int, float, np.ndarray))
        if isinstance(self.c_drag, np.ndarray):
            assert np.shape(self.c_drag) == self.shape
        assert isinstance(self.u_rms, (int, float))
        assert isinstance(self.kappa, (int, float, np.ndarray, NoneType))
        assert isinstance(self.nu, (int, float))
        assert isinstance(self.coriolis, (str, NoneType))
        if self.coriolis is not None:
            assert self.coriolis.lower() in self._coriolis_schemes
        assert isinstance(self.lat_0, (int, float, NoneType))
        if self.lat_0 is not None:
            assert -90.0 <= self.lat_0 <= 90.0
        assert isinstance(self.min_depth, (int, float))
        assert isinstance(self.dt, (int, float))
        assert np.shape(self.ob) == self.shape
        assert isinstance(self.boundary_condition, str)
        assert self.boundary_condition.lower() in self._boundary_schemes

    def __str__(self):
        """String representation of the ``doodson.BaseModel`` object"""
        properties = ["doodson.BaseModel"]
        shape = ", ".join(map(str, self.shape))
        properties.append(f"    shape: {shape}")
        constituents = ", ".join(self.constituents)
        properties.append(f"    constituents: {constituents}")
        return "\n".join(properties)

    def __repr__(self):
        """Representation of the ``doodson.BaseModel`` object"""
        return self.__str__()

    def __getitem__(self, key):
        return getattr(self, key)

    def __setitem__(self, key, value):
        setattr(self, key, value)


@functools.cache
def _parse_tide_potential_table() -> np.ndarray:
    """Read Cartwright-Tayler-Edden tide potential table"""
    table = pyTMD.constituents._cte1973_table
    return pyTMD.constituents._parse_tide_potential_table(table)


def _equilibrium_amplitude(degree: int, coef: np.ndarray) -> float:
    """
    Equilibrium tide amplitude for a constituent from the
    Cartwright-Tayler-Edden tables

    Parameters
    ----------
    degree: int
        Spherical harmonic degree of the constituent
    coef: np.ndarray
        Doodson coefficients of the constituent

    Returns
    -------
    Hs1: float
        amplitude of the equilibrium tide (meters)
    """
    CTE = _parse_tide_potential_table()
    valid = CTE["l"] == degree
    for i, key in enumerate(["tau", "s", "h", "p", "n", "pp"]):
        valid &= CTE[key] == int(coef[i])
    if not np.any(valid):
        return 0.0
    # find maximum amplitude for any constituents with
    # a matching Doodson coefficients
    amplitude = np.abs(CTE["Hs1"][valid])
    sign = np.sign(CTE["Hs1"][valid])
    i = np.argmax(amplitude)
    Hs1 = sign[i] * amplitude[i]
    return Hs1


def _amplitude(da: xr.DataArray):
    """
    Calculate the amplitude of a phasor DataArray

    Parameters
    ----------
    da: xr.DataArray
        Constituent DataArray with complex amplitude

    Returns
    -------
    amp: xarray.DataArray
        Tide model constituent amplitude
    """
    # calculate constituent amplitude
    amp = np.hypot(da.real, da.imag)
    amp.attrs["units"] = da.attrs.get("units", "")
    return amp


def _phase(da: xr.DataArray):
    """
    Calculate the phase of a phasor DataArray

    Parameters
    ----------
    da: xr.DataArray
        Constituent DataArray with complex amplitude

    Returns
    -------
    ph: xarray.DataArray
        Tide model constituent phase (degrees)
    """
    # calculate constituent phase and convert to degrees
    ph = np.degrees(np.arctan2(-da.imag, da.real))
    ph = ph.where(ph >= 0, ph + 360.0, drop=False)
    ph.attrs["units"] = "degrees"
    return ph


def _interpolate(
    ds,
    grid,
    node: str = "z",
    mask: np.ndarray | None = None,
    **kwargs,
):
    """
    Interpolate tide model variables to grid nodes

    Parameters
    ----------
    ds: xarray.Dataset
        Tide model dataset with constituent variables
    grid: doodson.CGrid
        Doodson grid object
    node: str, default 'z'
        Grid node type for interpolation ('z', 'u', or 'v')
    mask: np.ndarray or None, default None
        Boolean mask of valid grid nodes for interpolation
    kwargs: dict
        Additional keyword arguments for interpolation

    Returns
    -------
    out: xarray.Dataset
        Interpolated tide model dataset at specified grid nodes
    """
    coords = grid.coords[node]
    xg, yg = np.meshgrid(coords["x"], coords["y"])
    if mask is not None:
        # verify mask is boolean to enable proper indexing
        mask = np.asarray(mask, dtype=bool)
        # reduce coordinates to valid grid node and convert to model crs
        X, Y = ds.tmd.coords_as(xg[mask], yg[mask], crs=grid.crs, type="drift")
        # interpolate model to valid grid nodes
        tmp = ds.tmd.interp(X, Y, **kwargs)
        # reshape to output grid and fill outside of the mask with NaN
        out = xr.Dataset(coords=coords)
        for var in tmp.data_vars:
            field = np.full(grid.shape, np.nan, dtype=tmp[var].dtype)
            field[mask] = tmp[var].values
            out[var] = (("y", "x"), field)
    else:
        # convert coordinates to model crs
        X, Y = ds.tmd.coords_as(xg, yg, crs=grid.crs, type="grid")
        # interpolate model to grid nodes
        out = ds.tmd.interp(X, Y, **kwargs)
    # assign the grid coordinates and CRS to the output dataset
    out = out.assign_coords(coords)
    out.attrs["crs"] = grid.crs.to_wkt()
    return out
