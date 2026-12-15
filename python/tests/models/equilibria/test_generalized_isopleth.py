"""Generalized isopleths: end of a line where a phase vanishes."""

import numpy as np

import yaeos

PRESSURE = 10.0  # [bar]
BETA_FLOOR = 1e-9
# Phase fractions below this are not limited by the step control of
# create_generalized_isoz_line, so the line may end there.
T_TOL = 1e-2
# [K] The end is located within 1e-6 in ln T (2e-4 K at 184 K).


def ternary():
    """PR78 methane/CO2/heavy ternary of the native generalized_line
    tests."""
    tc = [190.564, 304.1282, 768.0]
    pc = [45.992, 73.773, 10.7]
    w = [0.01142, 0.22394, 0.8805]
    kij = np.array([[0.0, 0.1, 0.0], [0.1, 0.0, 0.2], [0.0, 0.2, 0.0]])
    model = yaeos.PengRobinson78(
        tc, pc, w, mixrule=yaeos.QMR(kij=kij, lij=np.zeros((3, 3)))
    )
    return model, np.array([0.2, 0.4, 0.4])


def test_isobar_reports_vanished_vapor():
    """Dew-to-bubble isobar with no trial phases: the vapor (main phase,
    column 0 of betas) vanishes at the bubble point and is reported."""
    model, z = ternary()
    nc = len(z)
    dew = model.saturation_temperature(z, PRESSURE, kind="dew", t0=500)
    bub = model.saturation_temperature(z, PRESSURE, kind="bubble", t0=200)

    line = model.generalized_isopleth(
        z=z,
        kinds_x=["vapor"],
        kind_w="liquid",
        x_l0=np.array([dew["y"]]),
        w0=dew["x"],
        betas0=[1 - 1e-10, 1e-10],
        p0=PRESSURE,
        t0=dew["T"],
        spec_variable=nc + 1 + 2,
        spec_variable_value=np.log(PRESSURE),
        ns0=nc + 1 + 1,
        s0=1e-10,
        ds0=1e-3,
        ws_stability=np.zeros((0, nc)),
        max_points=1000,
    )

    assert line["vanished_phase"] == 0
    assert not line["found_unstability"]
    assert abs(line["T"][-1] - bub["T"]) < T_TOL
    assert line["betas"][-1, 0] < 10 * BETA_FLOOR
