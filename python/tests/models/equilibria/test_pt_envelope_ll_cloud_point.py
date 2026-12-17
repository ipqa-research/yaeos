"""PT liquid-liquid line of CO2 + bicyclohexyl started at 1500 bar."""

import numpy as np
import pytest
import yaeos

# CO2 + bicyclohexyl, PR76 + HV-NRTL (two pairs of parameter vectors of a
# sequential fit; the members of a pair differ in one or a few bits).
_CO2_BCH = {
    "6A": (
        21.259354872769528,
        63.3555125258108,
        -0.1167225092382517,
        -0.09916437079513882,
        0.48228822146971134,
    ),
    "6B": (
        21.259354872769528,
        63.3555125258108,
        -0.1167225092382517,
        -0.09916437079513882,
        0.4822882214697114,
    ),
    "8A": (
        30.65141650667651,
        75.27235903999295,
        -0.12763204465493014,
        -0.13866688916547115,
        0.5061154319024556,
    ),
    "8B": (
        30.651416506676526,
        75.27235903999295,
        -0.12763204465493014,
        -0.13866688916547115,
        0.5061154319024556,
    ),
}
# Critical point of z at the end of the cloud-point line (independent
# `critical_point` calculation) and the cloud point at 1500 bar.
_CO2_BCH_CRITICAL = {"6": (318.3361, 818.507), "8": (321.7106, 752.788)}
_CO2_BCH_CLOUD_1500 = {"6": 323.399, "8": 325.835}


@pytest.mark.parametrize("case", list(_CO2_BCH))
def test_liquid_liquid_start_finds_the_cloud_point(case):
    """The liquid-liquid seed lands near the cloud point, not 120 K below.

    The scan for an unstable trial phase stops at a deep instability (200 K
    for pair 6, 250 K for pair 8, at 1500 bar) far below the cloud point
    (323-326 K). The first Newton solve converges only within a few K of
    the cloud point and returned an empty `NOT_CONVERGED` envelope in the
    four cases. The unstable trial phase is now tracked upwards in
    temperature. The line then goes through the critical point of `z` and
    does not depend on the last bits of the parameters.
    """
    g12, g21, gt12, gt21, alpha = _CO2_BCH[case]
    mixrule = yaeos.HVNRTL(
        alpha=np.array([[0.0, alpha], [alpha, 0.0]]),
        gji=np.array([[0.0, g12], [g21, 0.0]]),
        gjiT=np.array([[0.0, gt12], [gt21, 0.0]]),
    )
    model = yaeos.PengRobinson76(
        [304.21, 727.0], [73.83, 25.6], [0.223621, 0.427556], mixrule=mixrule
    )
    z = np.array([0.8005, 0.1995])

    env = model.phase_envelope_pt(
        z, kind="liquid-liquid", t0=350, p0=1500, ds0=0.001
    )

    pair = case[0]
    assert len(env["T"]) > 100
    assert env["P"][0] == pytest.approx(1500.0)
    assert env["T"][0] == pytest.approx(_CO2_BCH_CLOUD_1500[pair], abs=0.05)

    tc, pc = _CO2_BCH_CRITICAL[pair]
    cps = list(zip(env.critical_temperatures, env.critical_pressures))
    assert len(cps) == 3
    assert (tc, pc) == pytest.approx(cps[0], rel=1e-5)
