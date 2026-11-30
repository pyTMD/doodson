#!/usr/bin/env python
"""
forward.py
Written by Tyler Sutterley (11/2026)
Class for estimating non-linear parameters with a finite difference model
using a Crank-Nicolson scheme

REFERENCES:
    G. D. Egbert and S. Erofeeva, "Efficient Inverse Modeling of Barotropic
        Ocean Tides", Journal of Atmospheric and Oceanic Technology, (2002).
    F. W. Primeau and D. Newman, "Bifurcation structure of a wind-driven
        shallow water model with layer-outcropping", Ocean Modelling, (2007).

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
    model.py: base classes for hydrodynamic tide modeling

UPDATE HISTORY:
    Updated 11/2026: add momentum advection and finite amplitude terms
        add radiative open boundary conditions for time stepping
        add third-order upstream-biased momentum advection
        use total water depth for advection and finite amplitude forcing
        move linear operators to the base model class
        fix the Crank-Nicolson scheme and add astronomical forcing
        add open boundary conditions for multiple constituents
        add harmonic analysis of the model state during runs
        allow spatially variable quadratic drag coefficients
        add a split-implicit scheme for quadratic bottom drag
        add absolute time and nodal corrections for time stepping
        switch to using upper-case U and V to denote transports
        update forcing equation to possibly include SAL elevations
    Updated 05/2024: make subscriptable and allow item assignment
    Written 03/2024
"""

from __future__ import annotations

import numpy as np
import scipy.sparse
import scipy.sparse.linalg
import xarray as xr
import pyTMD.constituents
from doodson.model import CGrid, BaseModel

__all__ = ["ForwardModel"]


class ForwardModel(BaseModel):
    """
    Class for estimating non-linear parameters using a finite
    difference model with a Crank-Nicolson scheme
    :cite:p:`Egbert:2002ge,Primeau:2007ie`

    The model state is propagated in time following

    .. math::
        \\left(I + \\frac{\\Delta t}{2}L\\right)s^{*} =
        \\left(I - \\frac{\\Delta t}{2}L\\right)s^{n} +
        \\frac{\\Delta t}{2}\\left(F^{n} + F^{n+1}\\right)

    where :math:`L` is the linearized shallow water operator and
    :math:`F` is the astronomical forcing.

    With linear bottom drag, the drag terms are included in :math:`L`
    and :math:`s^{n+1} = s^{*}`.

    With quadratic bottom drag, the drag terms can be applied to
    the transports with a split-implicit step

    .. math::
        U^{n+1} = \\frac{U^{*}}{1 + \\Delta t\\,c_d|U^{*}|/H^2}

    or added explicitly to the right-hand side.

    Non-linear terms added to the right-hand side are integrated using an
    Adams-Bashforth scheme (``AB1``, ``AB2`` or ``AB3``).

    The non-linear terms (momentum advection, finite amplitude pressure
    gradients, and explicit quadratic drag) allow overtides and compound
    tides to be generated directly.

    Parameters
    ----------
    grid: doodson.CGrid
        Finite difference grid with bathymetry
    constituents: list, default []
        Tidal constituent IDs
    ramp: float, default 0.0
        time scale for linearly ramping the forcing (s)
    bottom_drag: str, default "implicit"
        method for applying the bottom drag term

        - ``'linear'``: linear drag
        - ``'implicit'``: quadratic bottom drag (split-implicit step)
        - ``'explicit'``: quadratic bottom drag (explicit right-hand side term)
    advection: bool, default False
        include the momentum advection terms
    advection_scheme: str, default "U3"
        interpolation of the advected velocities to the flux faces

        - ``'C2'``: centered second-order
        - ``'U3'``: third-order upstream-biased
        - ``'VI'``: vector-invariant with energy-conserving vorticity
          fluxes :cite:p:`Sadourny:1975io`
        - ``'AH'``: vector-invariant with energy-conserving vorticity
          fluxes weighted by triads of corners :cite:p:`Arakawa:1990ch`
    finite_amplitude: bool, default False
        include the finite amplitude pressure gradients and forcing,
        and use the total water depth for the momentum advection and
        quadratic bottom drag terms
    integration_scheme: str, default "AB2"
        Method for integrating explicit non-linear terms

        - ``'AB1'``: first-order Adams-Bashforth (forward Euler)
        - ``'AB2'``: second-order Adams-Bashforth
        - ``'AB3'``: third-order Adams-Bashforth
    **kwargs: dict
        keyword arguments for the ``BaseModel`` class
    """

    # inherit BaseModel class
    def __init__(self, grid: CGrid, constituents: list = [], **kwargs):
        # default keyword arguments
        # treatment of bottom drag
        kwargs.setdefault("bottom_drag", "implicit")
        self.ramp = kwargs.pop("ramp", 0.0)
        # nonlinear terms of the shallow water equations
        self.advection = bool(kwargs.pop("advection", False))
        self.advection_scheme = str(kwargs.pop("advection_scheme", "U3"))
        self.finite_amplitude = bool(kwargs.pop("finite_amplitude", False))
        self.integration_scheme = str(kwargs.pop("integration_scheme", "AB2"))
        # set initial model
        super().__init__(grid, constituents, **kwargs)
        # create iterator and stop index
        self.__index__ = 0
        self.__stop__ = 0

    def initialize(self, **kwargs):
        r"""Set the initial conditions for the model

        Parameters
        ----------
        t0: float, default 0.0
            initial time in seconds since epoch
        U0: np.ndarray, default np.zeros((ny, nx))
            initial transports in the x-direction (m\ :sup:`2`/s)
        V0: np.ndarray, default np.zeros((ny, nx))
            initial transports in the y-direction (m\ :sup:`2`/s)
        z0: np.ndarray, default np.zeros((ny, nx))
            initial height field (m)
        ob: dict, default {}
            complex elevations at open boundary nodes for each constituent
        epoch: str, np.datetime64 or None, default None
            Date and time (UTC) at model time zero

            If None: astronomical arguments are zero at the
            initialization and nodal corrections are neglected
        """
        # default initial conditions
        kwargs.setdefault("t0", 0.0)
        kwargs.setdefault("U0", np.zeros((self.ny, self.nx)))
        kwargs.setdefault("V0", np.zeros((self.ny, self.nx)))
        kwargs.setdefault("z0", np.zeros((self.ny, self.nx)))
        kwargs.setdefault("ob", {})
        kwargs.setdefault("epoch", None)
        # time variable
        self.t = np.float64(kwargs["t0"])
        # model time zero in Modified Julian days
        self.epoch = self._mjd_epoch(kwargs["epoch"])
        # complete state vector
        state = np.r_[
            np.ravel(kwargs["U0"]),
            np.ravel(kwargs["V0"]),
            np.ravel(kwargs["z0"]),
        ].astype(np.float64)
        # state vector at valid points
        self._s = state[self.imask]
        # angular frequencies of each constituent [rad/s]
        self._omega = np.zeros(len(self.constituents))
        # complex forcing and open boundary conditions
        self._F = np.zeros((len(self._s), len(self.constituents)), complex)
        self._Zp = np.zeros((self.size, len(self.constituents)), complex)
        self._ob = np.zeros((len(self._iob), len(self.constituents)), complex)
        for j, c in enumerate(self.constituents):
            self._omega[j] = self.omega(c)
            self._F[:, j] = self._forcing(c)[self.imask]
            self._Zp[:, j] = self._potential_elevation(c)
            # prescribe constituent heights at open boundary
            if self.has_ob and (c in kwargs["ob"]):
                name = f"{c} open boundary elevations"
                ob = self.grid._organize(kwargs["ob"][c], name, np.complex128)
                self._ob[:, j] = ob.flatten()[self._iob]
        # non-linear terms
        self._N = [None, None]
        # reset harmonic analysis
        self._reset()
        # setup the model operators and the model
        self._factorize()
        return self

    @staticmethod
    def _mjd_epoch(epoch) -> float | None:
        """Converts an epoch into days since 1858-11-17T00:00:00"""
        if epoch is not None:
            # Modified Julian Day of the tide epoch (1992-01-01T00:00:00)
            mjd_tide = 48622.0
            # find number of seconds between epochs
            epoch1 = np.datetime64(epoch, "ns")
            epoch2 = np.datetime64("1992-01-01T00:00:00", "ns")
            delta_time = (epoch1 - epoch2) / np.timedelta64(1, "s")
            # return the modified Julian day of the epoch
            return mjd_tide + delta_time / 86400.0

    def _nodal_modulation(self, t: float, c: str | list) -> np.ndarray:
        r"""
        Constituent complex phase factors incorporating nodal corrections
        :math:`f` and :math:`u` :cite:p:`Egbert:2002ge,Ray:2014fu`

        Parameters
        ----------
        t: float
            model time (seconds)
        c: str or list
            tidal constituent ID(s)

        Returns
        -------
        phase: np.ndarray
            complex phase factor for each constituent
        """
        c = [c] if isinstance(c, str) else list(c)
        # Modified Julian Day of the model time
        MJD = self.epoch + np.atleast_1d(t / 86400.0)
        # astronomical arguments (degrees) and nodal corrections
        pu, pf, G = pyTMD.constituents.arguments(
            MJD, c, corrections=self.corrections
        )
        th = np.radians(G[0, :]) + pu[0, :]
        return pf[0, :] * np.exp(1j * th)

    def _phase(self, t: float) -> np.ndarray:
        """Complex phase factors for each constituent at a given time"""
        if self.epoch is None:
            return np.exp(1j * self._omega * t)
        return self._nodal_modulation(t, self.constituents)

    def _factorize(self):
        """Initialize the linear system of equations"""
        # linear operator (with linear drag if not using quadratic drag)
        L = self._linear_operators()
        L = L[self.imask, :][:, self.imask]
        n = len(self.imask)
        I = scipy.sparse.eye_array(n, format="csr")
        # using a Crank-Nicolson scheme for the time step
        A = (I + (self.dt / 2.0) * L).tolil()
        B = (I - (self.dt / 2.0) * L).tolil()
        # equations for boundary nodes
        if self.has_radiative:
            # radiation rates at open boundary nodes
            self._gamma = self._radiation[self._iob]
        else:
            # replace equations at clamped open boundary nodes
            for i in self._iob_state:
                A.rows[i] = [i]
                A.data[i] = [1.0]
                B.rows[i] = []
                B.data[i] = []
        # prefactor operators for inversion (LU decomposition)
        # function for solving the sparse linear system
        self.solver = scipy.sparse.linalg.factorized(A.tocsc())
        self.rhs = B.tocsr()

    def _ramp(self, t: float) -> float:
        """Ramp function for the forcing"""
        if self.ramp > 0:
            return np.clip(t / self.ramp, 0.0, 1.0)
        return 1.0

    def forcing(self, t: float) -> np.ndarray:
        """Astronomical forcing at a given time

        Parameters
        ----------
        t: float
            time (seconds)
        """
        if len(self.constituents) == 0:
            return np.zeros(len(self.imask))
        phase = self._phase(t)
        return self._ramp(t) * np.real(self._F @ phase)

    def potential_elevation(self, t: float) -> np.ndarray:
        """Forcing potential (equilibrium tide and SAL) as elevations
        at a given time

        Parameters
        ----------
        t: float
            time (seconds)
        """
        if len(self.constituents) == 0:
            return np.zeros(self.size)
        phase = self._phase(t)
        return self._ramp(t) * np.real(self._Zp @ phase)

    def boundary(self, t: float) -> np.ndarray:
        """Elevations at open boundary nodes at a given time
        :cite:p:`Bennett:1976im`

        Parameters
        ----------
        t: float
            time (seconds)
        """
        if len(self.constituents) == 0:
            return np.zeros(len(self._iob))
        phase = self._phase(t)
        return self._ramp(t) * np.real(self._ob @ phase)

    def _drag_damping(self) -> np.ndarray:
        """
        Calculate the split-implicit damping factors for the
        quadratic bottom drag
        """
        state = self.state
        n = self.size
        U, V = state[:n], state[n : 2 * n]
        Hu = self.Hu.flatten()
        Hv = self.Hv.flatten()
        nl = self._nonlinear_operators
        # total depth at u and v nodes
        if self.finite_amplitude:
            z = state[2 * n :]
            Hu, Hv = self._total_depth(z, "u"), self._total_depth(z, "v")
        # transports at u and v nodes
        Vu = nl["Avu"] @ V
        Uv = nl["Auv"] @ U
        # linearized quadratic drag rates: c_d |U| / D^2
        ku = nl["cu"] * np.hypot(U, Vu) * self._inverse(Hu**2)
        kv = nl["cv"] * np.hypot(Uv, V) * self._inverse(Hv**2)
        # implicit damping factors (no damping of elevations)
        D = 1.0 / (1.0 + self.dt * np.r_[ku, kv, np.zeros(n)])
        return D[self.imask]

    def _reset(self):
        """Reset the accumulators for the harmonic analysis"""
        nb = 1 + 2 * len(self.constituents)
        self._G = np.zeros((nb, nb))
        self._R = np.zeros((nb, len(self._s)))
        self.__count__ = 0
        # model times of the first and last accumulated states
        self._record = [None, None]

    def _accumulate(self):
        """Add the current state to the harmonic analysis"""
        phase = self._phase(self.t)
        # calculate basis functions
        basis = np.r_[1.0, phase.real, phase.imag]
        self._G += np.outer(basis, basis)
        self._R += np.outer(basis, self._s)
        self.__count__ += 1
        # set or update record attributes
        if self._record[0] is None:
            self._record[0] = float(self.t)
        self._record[1] = float(self.t)

    def analyze(self) -> xr.DataTree:
        """
        Calculate the harmonic constants for each constituent from
        the accumulated model states

        Returns
        -------
        dtree: xr.DataTree
            complex elevations and transports for each constituent
        """
        # raise error if forward model has no recorded states
        if self.__count__ == 0:
            raise ValueError("No model states have been accumulated")
        # number of constituents
        nc = len(self.constituents)
        coeffs = np.linalg.lstsq(self._G, self._R, rcond=None)[0]
        states = {}
        for j, c in enumerate(self.constituents):
            # s = a cos(wt) + b sin(wt) = Re[(a - ib) exp(iwt)]
            hc = coeffs[1 + j, :] - 1j * coeffs[1 + nc + j, :]
            states[c] = self._expand(hc)
        return self.to_datatree(states)

    def step(self):
        """Calculate the fields at the next time step"""
        t0, t1 = self.t, self.t + self.dt
        # right-hand side using values at previous time step
        b = self.rhs @ self._s
        b += (self.dt / 2.0) * (self.forcing(t0) + self.forcing(t1))
        # add the explicit nonlinear terms
        if self.is_nonlinear:
            # integrate non-linear terms using Adams-Bashforth
            N = self.integrate()
            b += self.dt * N
        # enforce the boundary conditions at the next time step
        if self.has_radiative:
            # radiation toward the external elevations (Crank-Nicolson)
            ob = self.boundary(t0) + self.boundary(t1)
            b[self._iob_state] += (self.dt / 2.0) * self._gamma * ob
        elif self.has_ob:
            b[self._iob_state] = self.boundary(t1)
        # solve for the state at the next time step
        self._s = self.solver(b)
        # apply the quadratic bottom drag with a split-implicit step
        if self.bottom_drag.lower() == "implicit":
            self._s *= self._drag_damping()
        # add time step
        self.t = t1
        return self

    def integrate(self):
        """
        Explicit integration of non-linear terms using an Adams-Bashforth
        time stepping scheme :cite:p:`Durran:1991ct`
        """
        # forcing potential elevations
        if self.finite_amplitude:
            potential = self.potential_elevation(self.t)
        else:
            potential = None
        # get non-linear terms for state
        N = self._nonlinear_terms(
            self.state,
            potential=potential,
            finite_amplitude=self.finite_amplitude,
            advection=self.advection,
            drag=self.explicit_drag,
            advection_scheme=self.advection_scheme,
        )[self.imask]
        # integrate using Adams-Bashforth
        if self.integration_scheme.upper() == "AB1" or self._N[1] is None:
            # Euler first step
            psi = N
        elif self.integration_scheme.upper() == "AB2" or self._N[0] is None:
            # Two-step Adams-Bashforth
            psi = (3.0 * N - self._N[1]) / 2.0
        elif self.integration_scheme.upper() == "AB3":
            # Three-step Adams-Bashforth
            psi = (23.0 * N - 16.0 * self._N[1] + 5.0 * self._N[0]) / 12.0
        else:
            msg = f"Unknown integration scheme {self.integration_scheme}"
            raise ValueError(msg)
        # update non-linear terms for step
        self._N[0] = self._N[1]
        self._N[1] = N
        return psi

    def run(self, N: int, record: bool = False):
        """Run the model for a number of time steps

        Parameters
        ----------
        N: int
            number of time steps to run the model
        record: bool, default False
            accumulate states for harmonic analysis
        """
        self.__stop__ = self.__index__ + N
        for _ in self:
            if record:
                self._accumulate()
        return self

    @property
    def attrs(self) -> dict:
        """
        Model configuration attributes
        """
        # get attributes from BaseModel
        attributes = super().attrs
        # append ForwardModel attributes
        attributes["dt"] = float(self.dt)
        attributes["ramp"] = float(self.ramp)
        attributes["advection"] = str(self.advection)
        if self.advection:
            attributes["advection_scheme"] = str(self.advection_scheme.upper())
        attributes["finite_amplitude"] = str(self.finite_amplitude)
        attributes["integration_scheme"] = str(self.integration_scheme.upper())
        # model time zero in Modified Julian Days
        if getattr(self, "epoch", None) is not None:
            attributes["epoch"] = float(self.epoch)
        # model times of the states used in the harmonic analysis
        if getattr(self, "__count__", 0) > 0:
            attributes["analysis_start"] = self._record[0]
            attributes["analysis_end"] = self._record[1]
            attributes["analysis_samples"] = int(self.__count__)
        # return the attributes
        return attributes

    @property
    def state(self) -> np.ndarray:
        """Complete state vector on the full grid"""
        return self._expand(self._s)

    @property
    def U(self) -> np.ndarray:
        r"""Transports in the x-direction (m\ :sup:`2`/s)"""
        return self.state[: self.size].reshape(self.shape)

    @property
    def u(self) -> np.ndarray:
        r"""Currents in the x-direction (m/s)"""
        return self.U * self._inverse(self.Hu)

    @property
    def V(self) -> np.ndarray:
        r"""Transports in the y-direction (m\ :sup:`2`/s)"""
        return self.state[self.size : 2 * self.size].reshape(self.shape)

    @property
    def v(self) -> np.ndarray:
        r"""Currents in the y-direction (m/s)"""
        return self.V * self._inverse(self.Hv)

    @property
    def z(self) -> np.ndarray:
        """Elevations (m)"""
        return self.state[2 * self.size :].reshape(self.shape)

    @property
    def explicit_drag(self) -> bool:
        """Model includes explicit quadratic drag terms"""
        return self.bottom_drag.lower() == "explicit"

    @property
    def is_nonlinear(self) -> bool:
        """Model includes explicit nonlinear terms"""
        return self.advection or self.finite_amplitude or self.explicit_drag

    def __validate__(self):
        """Check if class inputs are appropriate"""
        super().__validate__()
        # check integration scheme
        if self.is_nonlinear:
            assert isinstance(self.integration_scheme, str)
            integration_scheme = self.integration_scheme.upper()
            if integration_scheme not in self._integration_schemes:
                msg = f"Unknown integration scheme {integration_scheme}"
                raise ValueError(msg)
        # check advection scheme
        if self.advection:
            assert isinstance(self.advection_scheme, str)
            advection_scheme = self.advection_scheme.upper()
            if advection_scheme not in self._advection_schemes:
                msg = f"Unknown advection scheme {advection_scheme}"
                raise ValueError(msg)

    def __str__(self):
        """String representation of the ``doodson.ForwardModel`` object"""
        properties = ["doodson.ForwardModel"]
        shape = ", ".join(map(str, self.shape))
        properties.append(f"    shape: {shape}")
        constituents = ", ".join(self.constituents)
        properties.append(f"    constituents: {constituents}")
        return "\n".join(properties)

    def __repr__(self):
        """Representation of the ``doodson.ForwardModel`` object"""
        return self.__str__()

    def __iter__(self):
        """Iterate over time steps"""
        return self

    def __next__(self):
        """Calculate the fields at the next time step"""
        # halt run if the iterator is greater than the stop index
        if self.__index__ >= self.__stop__:
            raise StopIteration
        # run for time step
        self.step()
        # add to counter
        self.__index__ += 1
        return self
