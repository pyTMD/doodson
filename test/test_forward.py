"""
test_forward.py (12/2026)
Tests the time stepping of the forward model

PYTHON DEPENDENCIES:
    numpy: Scientific Computing Tools For Python
        https://numpy.org
        https://numpy.org/doc/stable/user/numpy-for-matlab-users.html

UPDATE HISTORY:
    Written 12/2026
"""

import pytest
import numpy as np
import doodson


def _shelf_basin():
    """Basin with a shelf, closed to the west and open to the east"""
    g = doodson.CGrid(extent=[0, 10, 30, 38], spacing=[0.25, 0.25])
    x, y = np.meshgrid(g.x_z, g.y_z)
    hz = 20.0 + 3980.0 * np.clip((x - 1.0) / 5.0, 0.0, 1.0)
    mask = np.ones(g.shape, dtype=bool)
    mask[[0, -1], :] = False
    mask[:, 0] = False
    g.update(hz, mask=mask)
    # open boundary along the eastern edge
    ob = np.zeros(g.shape, dtype=bool)
    ob[1:-1, -1] = True
    return g, ob


def _run(scheme, nsteps=288, **kwargs):
    """Run the forward model with an integration scheme"""
    g, ob = _shelf_basin()
    kwargs.setdefault("advection", True)
    kwargs.setdefault("finite_amplitude", True)
    f = doodson.ForwardModel(
        g,
        ["m2"],
        ob=ob,
        dt=300.0,
        ramp=86400.0,
        advection_scheme="U3",
        integration_scheme=scheme,
        **kwargs,
    )
    f.initialize(ob={"m2": np.where(ob, 1.0 + 0.0j, 0.0j)})
    f.run(nsteps)
    return f


@pytest.mark.parametrize("bottom_drag", ["implicit", "explicit"])
def test_predictor_corrector(bottom_drag):
    """
    Test that the predictor-corrector scheme is consistent with the
    second-order Adams-Bashforth scheme
    """
    ab2 = _run("AB2", bottom_drag=bottom_drag)
    pc = _run("PC", bottom_drag=bottom_drag)
    assert np.isfinite(pc._s).all()
    # both schemes are second order (small differences after one day)
    scale = np.max(np.abs(ab2.z[np.isfinite(ab2.z)]))
    diff = np.nanmax(np.abs(pc.z - ab2.z))
    assert diff < 0.05 * scale


def test_predictor_corrector_linear():
    """Test that the corrector is skipped without nonlinear terms"""
    ab2 = _run("AB2", nsteps=50, advection=False, finite_amplitude=False)
    pc = _run("PC", nsteps=50, advection=False, finite_amplitude=False)
    assert np.array_equal(ab2._s, pc._s)


def test_integration_scheme():
    """Test that unknown integration schemes are rejected"""
    g, ob = _shelf_basin()
    with pytest.raises(ValueError, match="Unknown integration scheme"):
        doodson.ForwardModel(
            g, ["m2"], ob=ob, advection=True, integration_scheme="RK4"
        )
