"""PT liquid-liquid envelopes started at high pressure."""

import numpy as np
import pytest

from yaeos.envelopes import EnvelopeStatus


@pytest.mark.parametrize("p0", [800.0, 2000.0])
def test_liquid_liquid_line_has_only_true_critical_points(oil_b71, p0):
    """The line reports only the two critical points of the mixture.

    A near-trivial state on the spinodal used to be accepted as converged:
    the line followed the spinodal and reported several false critical
    points (e.g. 1957, 1520 and 1346 bar from 2000 bar).
    """
    model, z = oil_b71

    env = model.phase_envelope_pt(z, kind="liquid-liquid", p0=p0, t0=500)

    assert len(env["T"]) > 100
    cps = sorted(zip(env.critical_temperatures, env.critical_pressures))
    assert len(cps) == 2
    assert cps[0] == pytest.approx((297.543, 239.638), rel=1e-4)
    assert cps[1] == pytest.approx((604.263, 205.861), rel=1e-4)


def test_liquid_liquid_with_w0_respects_min_temperature(oil_b71):
    """A line started from `w0` below the minimum temperature is discarded.

    With `w0` given, `liquidliquid_min_temperature` used to be ignored: the
    first Newton solve could converge far from t0 (52.6 K from 1022 K for a
    nitrogen trial phase on a 2000 bar oil isobar) and the line was kept.
    Here a nearly pure heavy trial phase starts the line at 390.69 K, so a
    minimum of 400 K must discard it and one of 380 K must keep it.
    """
    model, z = oil_b71
    nc = len(z)
    w0 = np.full(nc, 1e-5)
    w0[-1] = 0.999
    w0 /= w0.sum()

    kept = model.phase_envelope_pt(
        z, kind="liquid-liquid", t0=500, p0=2000, w0=w0,
        liquidliquid_min_temperature=380,
    )
    assert kept["T"][0] == pytest.approx(390.69, abs=0.05)

    with pytest.warns(UserWarning, match="liquidliquid_min_temperature"):
        dropped = model.phase_envelope_pt(
            z, kind="liquid-liquid", t0=500, p0=2000, w0=w0,
            liquidliquid_min_temperature=400,
        )
    assert len(dropped["T"]) == 0
    assert dropped.end_status == EnvelopeStatus.NOT_CONVERGED
