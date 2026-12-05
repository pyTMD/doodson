"""
test_solve.py (12/2026)
Tests the frequency-domain and time-domain solutions of the shallow
water equations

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


def _shallow_basin():
    """Shallow channel closed to the west and open to the east"""
    g = doodson.CGrid(extent=[0, 10, 30, 38], spacing=[0.25, 0.25])
    mask = np.ones(g.shape, dtype=bool)
    mask[[0, -1], :] = False
    mask[:, 0] = False
    g.update(np.full(g.shape, 15.0), mask=mask)
    # open boundary along the eastern edge
    ob = np.zeros(g.shape, dtype=bool)
    ob[1:-1, -1] = True
    return g, ob


@pytest.mark.parametrize("bottom_drag", ["implicit", "explicit"])
def test_base_quadratic_drag(bottom_drag):
    """Test that the frequency-domain model rejects quadratic drag"""
    g, ob = _shallow_basin()
    with pytest.raises(AssertionError):
        doodson.BaseModel(g, ["m2"], ob=ob, bottom_drag=bottom_drag)


def test_frequency_kappa():
    """Test that frequency-domain solutions use supplied drag coefficients"""
    g, ob = _shallow_basin()
    zob = {"m2": np.where(ob, 1.0 + 0.0j, 0.0j)}
    kwargs = dict(ob=ob, astronomical=False)
    # weak and strong linear drag coefficients
    amp = {}
    for kappa in (1e-6, 1e-3):
        m = doodson.BaseModel(g, ["m2"], kappa=kappa, **kwargs)
        z = m.solve(ob=zob)["z"]["m2"].values
        amp[kappa] = np.nanmean(np.abs(z[1:-1, 1]))
    # stronger drag reduces the amplitude at the closed end
    assert amp[1e-3] < amp[1e-6]


def test_forward_solve():
    """Test that forward model solutions are from the harmonic analysis"""
    g, ob = _shallow_basin()
    # boundary elevations with a known amplitude and phase
    zob = {"m2": np.where(ob, 0.5 * np.exp(-1j * np.deg2rad(30.0)), 0.0j)}
    kwargs = dict(ob=ob, astronomical=False, kappa=1e-4)
    f = doodson.ForwardModel(
        g, ["m2"], dt=300.0, ramp=86400.0, bottom_drag="linear", **kwargs
    )
    f.initialize(ob=zob)
    # no states have been accumulated before time stepping
    with pytest.raises(ValueError, match="No model states"):
        f.solve()
    # spin up and record four days
    steps = int(4 * 86400 / f.dt)
    f.run(steps)
    f.run(steps, record=True)
    z = f.solve()["z"]["m2"].values
    # harmonic analysis recovers the clamped boundary elevations
    assert np.allclose(z[ob], zob["m2"][ob], atol=1e-6)
    # and the interior matches the frequency-domain solution
    m = doodson.BaseModel(g, ["m2"], **kwargs)
    expected = m.solve(ob=zob)["z"]["m2"].values
    valid = np.isfinite(expected) & ~ob
    scale = np.max(np.abs(expected[valid]))
    assert np.max(np.abs(z[valid] - expected[valid])) < 0.01 * scale
