"""
test_cgrid.py (11/2026)
Tests the creation of the Arakawa C-grid class

PYTHON DEPENDENCIES:
    numpy: Scientific Computing Tools For Python
        https://numpy.org
        https://numpy.org/doc/stable/user/numpy-for-matlab-users.html
    xarray: N-D labeled arrays and datasets in Python
        https://docs.xarray.dev/en/stable/

UPDATE HISTORY:
    Written 11/2026
"""

import pytest
import numpy as np
import xarray as xr
import doodson


def test_geographic_grid():
    """Test the finite difference grid"""
    g = doodson.CGrid(extent=[0, 360, -80, 80], spacing=[2, 2])
    assert g.shape == (80, 180)
    assert g.is_geographic and g.is_global
    assert np.isclose(g.x_z[0], 1.0) and np.isclose(g.x_u[0], 0.0)
    assert np.isclose(g.y_z[0], -79.0) and np.isclose(g.y_v[0], -80.0)
    # create a bathymetric grid
    hz = np.full(g.shape, 4000.0)
    hz[:, 10] = 0.0
    g.update(hz)
    # u nodes are on western faces (periodic in longitude)
    assert np.all(g.mask_u[:, 0] == 1)
    assert np.all(g.mask_u[:, 10] == 0) and np.all(g.mask_u[:, 11] == 0)
    # v nodes are on southern faces (closed at the southern edge)
    assert np.all(g.mask_v[0, :] == 0)
    assert np.allclose(g.hu[g.mask_u == 1], 4000.0)


def test_projected_grid():
    # projected grid
    p = doodson.CGrid(
        extent=[-1e6, 1e6, -1e6, 1e6],
        spacing=[1e4, 1e4],
        crs=3413,
    )
    assert p.shape == (200, 200)
    assert p.is_projected and p.is_stereographic and not p.is_global
    dx, dy = p.get_step_size(p.x_z, p.y_z)
    assert np.all(dx > 0) and np.allclose(dx, dy)


def test_step_size():
    """Test grid step sizes for different coordinate reference systems"""
    # geographic grid with spherical and ellipsoidal Earth models
    g = doodson.CGrid(
        extent=[0, 10, -80, 80],
        spacing=[1, 1],
    )
    e = doodson.CGrid(
        extent=[0, 10, -80, 80],
        spacing=[1, 1],
        assume_spherical=False,
    )
    dxs, dys = g.get_step_size(g.x_z, g.y_z)
    dxe, dye = e.get_step_size(e.x_z, e.y_z)
    # ellipsoidal and spherical steps agree to within the flattening
    assert np.allclose(dxe, dxs, rtol=2 * g.flat)
    assert np.allclose(dye, dys, rtol=2 * g.flat)
    # meridional degree is longer at the poles than at the equator
    assert dye[-1, 0] > dye[g.ny // 2, 0]


def test_initialize():
    """Test creating a grid from a bathymetry data array"""
    g = doodson.CGrid(extent=[0, 10, 30, 38], spacing=[0.5, 0.5])
    x, y = np.meshgrid(g.x_z, g.y_z)
    hz = 200.0 + 3800.0 * np.clip(x / 6.0, 0.0, 1.0)
    hz[0, :] = 0.0
    hz[-1, :] = 0.0
    hz[:, 0] = 0.0
    g.update(hz)
    # convert to xarray data array
    hz = xr.DataArray(
        g.hz,
        dims=("y", "x"),
        coords=dict(y=g.y_z, x=g.x_z),
    )
    # descending coordinates should be reordered
    grid = doodson.CGrid.initialize(
        hz.sortby("y", ascending=False),
        crs=4326,
    )
    assert np.allclose(grid.extent, g.extent)
    assert np.allclose(grid.spacing, g.spacing)
    assert np.allclose(grid.hz, g.hz)
