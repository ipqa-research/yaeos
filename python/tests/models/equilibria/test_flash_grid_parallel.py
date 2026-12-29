"""The parallel grid of flashes must give the same results as the serial one.

Before, all the threads shared the flag that marks an active volume solve, so
a thread could skip the composition derivatives that another one needed, and
most of the two-phase points of a grid were lost.
"""

import numpy as np

import pytest

import yaeos
from yaeos.lib import yaeos_c

# Methane + n-butane, critical constants in K and bar
TC = np.array([190.564, 425.12])
PC = np.array([45.99, 37.96])
W = np.array([0.0115, 0.2])
ZC = np.array([0.286, 0.274])
KIJ = np.array([[0.0, 0.01], [0.01, 0.0]])
Z = np.array([0.4, 0.6])

# About half of these points are two-phase
PRESSURES = np.linspace(5, 120, 31)
TEMPERATURES = np.linspace(250, 400, 30)


def pr76():
    return yaeos.PengRobinson76(TC, PC, W)


def pr76_qmr():
    mixrule = yaeos.QMR(KIJ, 0 * KIJ)
    return yaeos.PengRobinson76(TC, PC, W, mixrule=mixrule)


def pr76_mhv():
    ge_model = yaeos.NRTL(0 * KIJ, 3000 * KIJ, 20 * KIJ)
    mixrule = yaeos.MHV(ge_model, q=-0.53)
    return yaeos.PengRobinson76(TC, PC, W, mixrule=mixrule)


def rkpr():
    return yaeos.RKPR(TC, PC, W, ZC)


def pc_saft():
    return yaeos.PCSAFT([1.0, 2.3316], [3.7039, 3.7086], [150.03, 222.88])


# PC-SAFT is slower, so its grid is coarser. Before, it crashed: the threads
# also shared the stack of the reverse-mode differentiation.
@pytest.mark.parametrize(
    "build_model, step",
    [(pr76, 1), (pr76_qmr, 1), (pr76_mhv, 1), (rkpr, 1), (pc_saft, 4)],
)
def test_parallel_grid_equals_serial(build_model, step):
    """Same phase fraction, volumes and compositions at every point."""
    model = build_model()
    pressures = PRESSURES[::step]
    temperatures = TEMPERATURES[::step]

    # By keyword at the wrapper: `flash_pt_grid` exchanges P and T (issue #241)
    grid = yaeos_c.flash_grid(
        model.id, Z, ts=temperatures, ps=pressures, parallel=True
    )
    x, y, v_x, v_y, beta = grid[:5]

    n_split = 0
    for i, pressure in enumerate(pressures):
        for j, temperature in enumerate(temperatures):
            point = model.flash_pt(Z, pressure, temperature)
            compare = [
                (beta[i, j], point["beta"]),
                (x[i, j], point["x"]),
                (y[i, j], point["y"]),
            ]
            if 0 < point["beta"] < 1:
                # Without a phase split the volumes are not defined
                n_split += 1
                compare += [
                    (v_x[i, j], point["Vx"]),
                    (v_y[i, j], point["Vy"]),
                ]
            # Same code and same input: only round-off is allowed
            for parallel, serial in compare:
                np.testing.assert_allclose(
                    parallel,
                    serial,
                    rtol=1e-10,
                    err_msg=f"P = {pressure} bar, T = {temperature} K",
                )

    # The grid must contain both kinds of points to be a useful test
    assert 0.2 < n_split / beta.size < 0.8
