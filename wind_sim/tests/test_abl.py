import math

import numpy as np
import pytest

from windhazard.cfd.abl import ABLError, ABLProfile, flow_vector, local_to_cfd_angle, rotate_xy


@pytest.mark.parametrize("deg, expected", [
    (0, (0.0, -1.0)),     # north wind blows toward south
    (90, (-1.0, 0.0)),    # east wind blows toward west
    (180, (0.0, 1.0)),    # south wind blows toward north
    (270, (1.0, 0.0)),    # west wind blows toward east
])
def test_flow_vector_meteorological_convention(deg, expected):
    assert flow_vector(deg) == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize("deg", [0, 45, 90, 135, 180, 225, 270, 315])
def test_cfd_rotation_maps_flow_to_plus_x(deg):
    fx, fy = flow_vector(deg)
    phi = local_to_cfd_angle(deg)
    rx, ry = rotate_xy(np.array(fx), np.array(fy), phi)
    assert float(rx) == pytest.approx(1.0) and float(ry) == pytest.approx(0.0, abs=1e-12)
    # round trip
    bx, by = rotate_xy(rx, ry, -phi)
    assert (float(bx), float(by)) == pytest.approx((fx, fy), abs=1e-12)


def test_profile_reproduces_reference_speed():
    p = ABLProfile(u_ref=20.0, z_ref=10.0, z0=0.05)
    assert float(p.velocity(10.0)) == pytest.approx(20.0)
    assert p.u_star == pytest.approx(0.41 * 20 / math.log((10 + 0.05) / 0.05))


def test_profile_with_displacement():
    p = ABLProfile(u_ref=20.0, z_ref=30.0, z0=1.0, d=10.0)
    assert float(p.velocity(30.0)) == pytest.approx(20.0)
    assert float(p.velocity(5.0)) == 0.0  # below d: clipped


def test_k_epsilon_consistency():
    """Richards & Hoxey: eps = Cmu^0.75 k^1.5 / (kappa (z+z0)) holds for the profile."""
    p = ABLProfile(u_ref=20.0, z_ref=10.0, z0=0.05)
    z = np.array([1.5, 10.0, 50.0])
    eps_from_k = p.cmu**0.75 * p.k**1.5 / (p.kappa * (z + p.z0))
    np.testing.assert_allclose(p.epsilon(z), eps_from_k, rtol=1e-12)


@pytest.mark.parametrize("kw", [dict(z0=0.0), dict(z0=1.0, d=5.0, z_ref=10.0), dict(d=-1.0)])
def test_inconsistent_parameters_raise(kw):
    args = dict(u_ref=20.0, z_ref=10.0, z0=0.05) | kw
    with pytest.raises(ABLError):
        ABLProfile(**args)


def test_warning_when_first_cell_below_z0():
    p = ABLProfile(u_ref=20.0, z_ref=10.0, z0=0.5)
    assert any("wall function" in w for w in p.consistency_warnings(0.2, 1.5))
    assert not ABLProfile(20.0, 10.0, 0.05).consistency_warnings(0.1, 1.5)
