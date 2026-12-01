"""Px envelopes: termination status and first point."""

import numpy as np

import pytest

import yaeos
from yaeos.envelopes import EnvelopeStatus


def sym(value):
    """Symmetric binary interaction matrix."""
    return np.array([[0.0, value], [value, 0.0]], order="F")


def co2_model(tc2, pc2, w2, kij):
    """PR76 CO2 + second component with constant kij."""
    return yaeos.PengRobinson76(
        [304.21, tc2],
        [73.83, pc2],
        [0.223621, w2],
        mixrule=yaeos.QMR(kij=sym(kij), lij=np.zeros((2, 2), order="F")),
    )


def bubble_line(model, temperature, **kwargs):
    """Bubble line from the pure second component towards CO2."""
    return model.phase_envelope_px(
        z0=[0, 1],
        zi=[1, 0],
        temperature=temperature,
        kind="bubble",
        ds0=1e-3,
        a0=0.01,
        max_points=1000,
        **kwargs,
    )


def test_status_enum_values():
    """The Python enumeration mirrors the Fortran codes."""
    assert [s.value for s in EnvelopeStatus] == list(range(9))
    assert EnvelopeStatus(1) is EnvelopeStatus.CRITICAL


def test_binary_line_ends_at_the_critical_point():
    """CO2 + n-C16 at 313.2 K ends exactly at an x = y critical point."""
    model = co2_model(723.0, 14.0, 0.717404, 0.05)
    env = bubble_line(model, 313.2)

    assert env.end_status is EnvelopeStatus.CRITICAL
    assert len(env.critical_pressures) == 1
    x = env.main_phases_compositions[-1, 0, :]
    w = env.reference_phase_compositions[-1, :]
    np.testing.assert_allclose(x, w, atol=1e-12)
    assert env.pressures[-1] == pytest.approx(env.critical_pressures[0])

    # Slicing keeps the status
    assert env[:5].end_status is EnvelopeStatus.CRITICAL


def test_line_without_critical_point_reaches_the_pressure_limit():
    """CO2 + n-C16 at 353.2 K (kij 0.105) has no critical point."""
    model = co2_model(723.0, 14.0, 0.717404, 0.105)
    env = bubble_line(model, 353.2)

    assert env.end_status is EnvelopeStatus.MAX_PRESSURE
    assert len(env.critical_pressures) == 0
    x = env.main_phases_compositions[:, 0, 0]
    w = env.reference_phase_compositions[:, 0]
    assert np.all(np.abs(np.diff(x)) < 0.2)
    assert np.all(np.abs(np.diff(w)) < 0.2)
    assert env.pressures.max() > 4000


@pytest.mark.parametrize("p0", [None, 0.1, 10.0, 40.0, 100.0])
def test_first_point_near_the_heavy_critical_temperature(p0):
    """CO2 + n-C4 at 418.1 K (n-C4 Tc 425.12 K) starts for any p0.

    The saturation point from most pressures is the trivial solution; the
    line must then start from the pure-component vapor pressure.
    """
    model = co2_model(425.12, 37.96, 0.200164, 0.13)
    env = bubble_line(model, 418.1, p0=p0)

    assert env.end_status is EnvelopeStatus.CRITICAL
    assert len(env.pressures) > 10
    x = env.main_phases_compositions[0, 0, :]
    w = env.reference_phase_compositions[0, :]
    assert np.max(np.abs(x - w)) > 1e-3
    psat = model.pure_saturation_pressure(1, 418.1)["P"]
    assert env.pressures[0] > psat


def test_trivial_start_is_reported():
    """A first point with equal phases gives an empty NOT_CONVERGED line."""
    model = co2_model(723.0, 14.0, 0.717404, 0.05)
    z = np.array([0.01, 0.99])
    env = model.phase_envelope_px_mp(
        [0, 1],
        [1, 0],
        313.2,
        x_l0=[z],
        w0=z,
        betas0=[1],
        p0=10.0,
        alpha0=0.01,
        ns0=5,
        ds0=1e-3,
        kinds_x=["liquid"],
        kind_w="vapor",
    )
    assert env.end_status is EnvelopeStatus.NOT_CONVERGED
    assert len(env.pressures) == 0
