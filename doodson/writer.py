#!/usr/bin/env python
"""
writer.py
Written by Tyler Sutterley (11/2026)
xarray extensions for writing tidal outputs

PYTHON DEPENDENCIES:
    numpy: Scientific Computing Tools For Python
        https://numpy.org
        https://numpy.org/doc/stable/user/numpy-for-matlab-users.html
    pyproj: Python interface to PROJ library
        https://pypi.org/project/pyproj/
        https://pyproj4.github.io/pyproj/
    xarray: N-D labeled arrays and datasets in Python
        https://docs.xarray.dev/en/stable/

UPDATE HISTORY:
    Written 11/2026
"""

import datetime
import pathlib
import warnings
import numpy as np
import pyproj
import xarray as xr

# default variable encoding
_encoding = {"zlib": True, "complevel": 9}


# PURPOSE: utilities for xarray DataTrees
@xr.register_datatree_accessor("write")
class DataTree:
    """
    Accessor for extending an ``xarray.DataTree`` for writing tidal outputs
    """

    def __init__(self, dtree):
        self._dtree = dtree

    def to_netcdf(
        self,
        path: str | pathlib.Path,
        groups: tuple = ("z", "U", "V"),
        **kwargs,
    ):
        """
        Writes tidal data to netCDF4 files

        Parameters
        ----------
        path: str | pathlib.Path
            Output directory for netCDF4 files
        groups: tuple, default ("z", "U", "V")
            Groups of the ``DataTree`` to write

            - ``'z'``: tidal elevations
            - ``'U'``: tidal transports along the x-axis
            - ``'V'``: tidal transports along the y-axis
        kwargs: dict
            Additional keyword arguments for ``Dataset.write.to_netcdf``
        """
        for key in self._dtree.children:
            # only write groups of interest
            if key not in groups:
                continue
            # convert leaf of datatree to dataset
            ds = self._dtree[key].to_dataset()
            ds.attrs.update(self._dtree.attrs)
            ds.attrs["group"] = ds.attrs.get("group", key)
            # write dataset to output
            output = pathlib.Path(path).joinpath(key)
            ds.write.to_netcdf(output, **kwargs)


# PURPOSE: utilities for xarray Datasets
@xr.register_dataset_accessor("write")
class Dataset:
    """
    Accessor for extending an ``xarray.Dataset`` for writing tidal outputs
    """

    def __init__(self, ds):
        self._ds = ds

    # PURPOSE: output tidal constituent file in netCDF format
    def to_netcdf(
        self,
        path: str | pathlib.Path,
        encoding: dict = _encoding,
        dtype: str | None = None,
        grid_mapping_name: str | None = "crs",
        **kwargs,
    ):
        """
        Writes tidal data to netCDF4 files

        Schema based on the GOT-netcdf format :cite:p:`Ray:2025uo`

        Parameters
        ----------
        path: str | pathlib.Path
            Output directory for netCDF4 files
        encoding: dict, default {"zlib": True, "complevel": 9}
            netCDF4 variable compression settings
        dtype: str or None, default None
            Output data type for amplitudes and phases

            Default is the data type of the constituents
        grid_mapping_name: str or None, default 'crs'
            Variable name for the coordinate reference system

            None uses the ``grid_mapping_name`` of the CRS
        kwargs: dict
            Additional keyword arguments for ``xarray`` netCDF4 writer
        """
        from doodson.model import _amplitude, _phase

        # tilde-expand output path
        path = pathlib.Path(path).expanduser().absolute()
        # create output directory if non-existent
        path.mkdir(parents=True, exist_ok=True)
        # get the time of file creation
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        # get group attribute
        group = self._ds.attrs.get("group")
        # variable name for the coordinate reference system
        if grid_mapping_name is None:
            cf = self.crs.to_cf()
            grid_mapping_name = cf.get("grid_mapping_name", "crs")
        # default output attributes (calculated once for all variables)
        attrs = _attributes(self.crs, grid_mapping_name)
        # for each variable
        for v in self._ds.data_vars:
            # output dataset and encoding
            out = xr.Dataset()
            enc = {}
            # add coordinate reference system variable
            out[grid_mapping_name] = ((), np.byte())
            enc[grid_mapping_name] = dict(dtype="int8")
            # get variable for output
            if v in ("bathymetry", "mask"):
                # get variable
                out[v] = self._ds[v].copy()
                # update encoding and variable attributes
                out[v].attrs.update(attrs[v][group])
                enc[v] = dict(encoding)
            else:
                # define and fill constituent ID
                out.attrs["Constituent"] = str(v)
                # calculate amplitude and phase
                out["amplitude"] = _amplitude(self._ds[v])
                out["phase"] = _phase(self._ds[v])
                # update encoding and variable attributes
                for var in ("amplitude", "phase"):
                    out[var].attrs.update(attrs[var][group])
                    enc[var] = dict(encoding)
                    # add datatype to encoding if specified
                    if dtype is not None:
                        enc[var]["dtype"] = dtype
            # update coordinate and crs attributes
            for coord in ("x", "y", grid_mapping_name):
                out[coord].attrs.update(attrs[coord])
            # update attributes
            out.attrs.update(attrs["ROOT"])
            out.attrs.update(self._ds.attrs)
            out.attrs["date_created"] = now
            # update root attributes
            out.attrs["group"] = group
            # write netCDF4 file
            output = path.joinpath(f"{v}.nc")
            out.to_netcdf(output, mode="w", encoding=enc, **kwargs)

    @property
    def crs(self):
        """
        Coordinate reference system of Dataset
        """
        attr = self._ds.attrs.get("crs", 4326)
        return pyproj.CRS.from_user_input(attr)

    @property
    def attrs(self) -> dict:
        """
        Default Dataset attributes
        """
        # return attributes
        return _attributes(self.crs, "crs")


def _attributes(crs: pyproj.CRS, grid_mapping_name: str | None) -> dict:
    """
    Default netCDF4 attributes for writer

    Parameters
    ----------
    crs: pyproj.CRS
        Coordinate reference system of dataset
    grid_mapping_name: str or None, default None
        Variable name for coordinate reference system
    """
    from doodson.version import full_version, project_name

    # output attributes
    attributes = dict()
    # provenance attributes
    attributes["ROOT"] = dict(
        software_reference=project_name,
        software_version=full_version,
        Conventions="CF-1.11",
        crs=crs.to_wkt(),
    )
    # grid mapping name
    crs_to_cf = crs.to_cf()
    if grid_mapping_name is None:
        grid_mapping_name = crs_to_cf.get("grid_mapping_name", "crs")
    # coordinate reference system attributes
    cs_to_cf = crs.cs_to_cf()
    attributes[grid_mapping_name] = dict(crs_to_cf)
    standard_name = crs_to_cf["grid_mapping_name"].title()
    attributes[grid_mapping_name]["standard_name"] = standard_name
    # EPSG code
    epsg = crs.to_epsg()
    if epsg is not None:
        attributes[grid_mapping_name]["spatial_epsg"] = epsg
    # well-known text (wkt)
    attributes[grid_mapping_name]["spatial_ref"] = crs.to_wkt()
    # suppress warning about losing information in PROJ strings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        proj4_params = crs.to_proj4()
        crs_to_dict = crs.to_dict()
    # PROJ4 parameters
    attributes[grid_mapping_name]["proj4_params"] = proj4_params
    # latitude of_projection origin
    lat_0 = crs_to_dict.get("lat_0", None)
    att_name = "latitude_of_projection_origin"
    if att_name not in attributes[grid_mapping_name] and lat_0 is not None:
        attributes[grid_mapping_name][att_name] = lat_0
    # attributes for x and y coordinates
    for cf in cs_to_cf:
        axis = cf["axis"].lower()
        attributes[axis] = dict(grid_mapping=grid_mapping_name)
        for att_name, att_val in cf.items():
            attributes[axis][att_name] = att_val
    # bathymetry
    attributes["bathymetry"] = dict(
        z=dict(
            standard_name="ocean_depth",
            long_name="ocean depth",
            units="m",
            grid_mapping=grid_mapping_name,
        ),
        U=dict(
            standard_name="ocean_depth",
            long_name="ocean depth at u-locations",
            units="m",
            grid_mapping=grid_mapping_name,
        ),
        V=dict(
            standard_name="ocean_depth",
            long_name="ocean depth at v-locations",
            units="m",
            grid_mapping=grid_mapping_name,
        ),
    )
    # land-sea mask
    attributes["mask"] = dict(
        z=dict(
            standard_name="sea_binary_mask",
            long_name="land-sea mask",
            units="1",
            grid_mapping=grid_mapping_name,
        ),
        U=dict(
            standard_name="sea_binary_mask",
            long_name="land-sea mask at u-locations",
            units="1",
            grid_mapping=grid_mapping_name,
        ),
        V=dict(
            standard_name="sea_binary_mask",
            long_name="land-sea mask at v-locations",
            units="1",
            grid_mapping=grid_mapping_name,
        ),
    )
    # U and V are transports along the projected x- and y-axes
    # (not eastward and northward components)
    # constituent amplitudes
    attributes["amplitude"] = dict(z={}, U={}, V={})
    attributes["amplitude"]["z"] = dict(
        units="m",
        long_name="Tide height amplitude",
        standard_name="tide_height",
        description="tide height on zeta-grid",
        grid_mapping=grid_mapping_name,
    )
    attributes["amplitude"]["U"] = dict(
        units="m**2/s",
        long_name="Tidal transport amplitude",
        standard_name="x_tidal_transport",
        description="tidal transport along the x-axis on u-grid",
        grid_mapping=grid_mapping_name,
    )
    attributes["amplitude"]["V"] = dict(
        units="m**2/s",
        long_name="Tidal transport amplitude",
        standard_name="y_tidal_transport",
        description="tidal transport along the y-axis on v-grid",
        grid_mapping=grid_mapping_name,
    )
    # constituent phases
    attributes["phase"] = dict(z={}, U={}, V={})
    attributes["phase"]["z"] = dict(
        units="degrees",
        long_name="Greenwich tide phase lag",
        standard_name="tide_height_phase",
        description="tide height phase lag on zeta-grid",
        grid_mapping=grid_mapping_name,
    )
    attributes["phase"]["U"] = dict(
        units="degrees",
        long_name="Greenwich tide phase lag",
        standard_name="x_tidal_transport_phase",
        description="phase lag of tidal transport along the x-axis on u-grid",
        grid_mapping=grid_mapping_name,
    )
    attributes["phase"]["V"] = dict(
        units="degrees",
        long_name="Greenwich tide phase lag",
        standard_name="y_tidal_transport_phase",
        description="phase lag of tidal transport along the y-axis on v-grid",
        grid_mapping=grid_mapping_name,
    )
    # return attributes
    return attributes
