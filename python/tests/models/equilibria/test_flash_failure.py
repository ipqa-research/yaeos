"""Failed two-phase flashes and the tm of their phases."""

import numpy as np
import pytest

import yaeos


def bitumen_butane_water():
    """PR78 + QMR model and feed of the n-butane/bitumen/water system.

    J. Gao, R. Okuno and H. A. Li, SPE J. (2016), doi: 10.2118/180736-pa
    (fixture ``oil_gao`` of the native tests).
    """
    tc = [647.05, 425.15, 708.15, 768.25, 998.15, 1346.05]
    pc = [220.64, 37.96, 21.46, 15.07, 13.64, 10.45]
    w = [0.3433, 0.2014, 0.8423, 0.9429, 1.0225, 1.1486]
    kij = np.zeros((6, 6))
    kij[0, 1:] = kij[1:, 0] = [0.636, 0.2006, 0.1694, 0.1694, 0.1694]
    kij[1, 2:] = kij[2:, 1] = [-0.0005, -0.0011, -0.0018, -0.0031]
    model = yaeos.PengRobinson78(
        tc, pc, w, mixrule=yaeos.QMR(kij=kij, lij=np.zeros((6, 6)))
    )
    z = np.array([0.6202, 0.3702, 0.0051, 0.0023, 0.0014, 0.0008])
    return model, z


# First point of the bubble line from 200 K (peer workflow, Fluid C).
PRESSURE = 2.912063049563314  # [bar]
TEMPERATURE = 200.0  # [K]


def test_failed_flash_warns_and_its_phase_has_infinite_tm():
    """A NaN flash warns, and tm of its phase is inf, not NaN.

    A NaN tm made ``np.argmin`` pick the failed flash over the valid one
    (tm ~ -8.5), and the three-phase line was never traced.
    """
    model, z = bitumen_butane_water()
    tms = []
    for i in range(len(z)):
        k0 = np.full(len(z), 0.1)
        k0[i] = 1000
        fr = model.flash_pt(z, PRESSURE, TEMPERATURE, k0=k0)
        if i == 1:
            assert np.isnan(fr["beta"])
        tms.append(model.stability_tm(z, fr["y"], PRESSURE, TEMPERATURE))

    assert not np.any(np.isnan(tms))
    assert np.argmin(tms) == 0
    assert tms[0] == pytest.approx(-8.5077, abs=1e-3)
    assert tms[1] == np.inf


def test_failed_flash_warning():
    model, z = bitumen_butane_water()
    k0 = np.full(len(z), 0.1)
    k0[1] = 1000
    with pytest.warns(RuntimeWarning, match="flash_pt failed"):
        model.flash_pt(z, PRESSURE, TEMPERATURE, k0=k0)
