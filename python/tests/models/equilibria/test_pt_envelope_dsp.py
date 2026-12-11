"""Three-phase PT lines of oil B71 and the DSPs between them.

The lines are those of the oil B71 phase diagram (PR78 + QMR):

- the low-pressure line from the self-crossing of the dew line
  (~305.46 K, ~330.9 bar), with ``"stable"`` root kinds;
- the isolated three-phase bubble line B3, from a flash at the first point
  of the bubble line.

They cross twice: at ~259.41 K / 31.66 bar their main phases agree (a DSP)
and at ~258.67 K / 25.13 bar they differ by ~0.06 in mole fraction (the
lines only cross in the PT plane). Values from the native test
``test_phase_diagram_oil_b71.f90``.
"""

import warnings

import numpy as np
import pytest

from yaeos.envelopes import EnvelopeStatus
from yaeos.lib import yaeos_c

DSP_T = 259.41  # True DSP between B3 and the self-crossing line [K]
DSP_P = 31.66  # [bar]
FALSE_T = 258.67  # Crossing with different main phases [K]
FALSE_P = 25.13  # [bar]
SWITCH_T = 257.75  # Stable-root switch of the self-crossing line [K]
SWITCH_P = 16.93  # [bar]
TOL_T = 0.3  # Tolerance of crossing temperatures [K]
TOL_P = 0.3  # Tolerance of crossing pressures [bar]


@pytest.fixture(scope="module")
def lines(oil_b71):
    """Model, feed, low-pressure self-crossing line and B3 of oil B71."""
    model, z = oil_b71
    nc = len(z)

    dew = model.phase_envelope_pt(
        z, kind="dew", t0=300, p0=0.05, stop_pressure=2000
    )
    ts, ps, ii, jj = yaeos_c.find_self_intersections(dew["T"], dew["P"])
    found = ~np.isnan(ts)
    i, j = int(ii[found][0]), int(jj[found][0])
    low_pressure = model.phase_envelope_pt_mp(
        z=z,
        x_l0=[dew["x"][j][0], dew["w"][i]],
        w0=dew["w"][j],
        betas0=[1, 0],
        p0=ps[found][0],
        t0=ts[found][0],
        ns0=2 * nc + 2,
        ds0=1e-5,
        kinds_x=["stable", "stable"],
        kind_w="stable",
        stop_pressure=2010,
    )

    bubble = model.phase_envelope_pt(z, kind="bubble", t0=200, p0=20, ds0=0.01)
    p0, t0 = bubble["P"][0], bubble["T"][0]
    flashes = []
    for heavy in (0, nc - 1):
        k0 = np.full(nc, 0.1)
        k0[heavy] = 1000
        fr = model.flash_pt(z, p0, t0, k0=k0)
        flashes.append((model.stability_tm(z, fr["y"], p0, t0), fr))
    tm, fr = min(flashes, key=lambda f: f[0])
    assert tm < 0
    b3 = model.phase_envelope_pt_mp(
        z=z,
        x_l0=[fr["x"], fr["y"]],
        w0=bubble["w"][0],
        betas0=[1 - fr["beta"], fr["beta"]],
        p0=p0,
        t0=t0,
        ns0=2 * nc + 4,
        ds0=1e-4,
        kinds_x=["liquid", "liquid"],
        kind_w="vapor",
        stop_pressure=2010,
    )
    return model, z, low_pressure, b3


def test_line_ends_at_stable_root_switch(lines):
    """The line ends where the stable root switches; it does not jump.

    It used to jump to ~252.0 K at the same pressure and continue on
    another three-phase line.
    """
    _, _, low_pressure, _ = lines
    assert low_pressure.end_status == EnvelopeStatus.DISCONTINUITY
    assert low_pressure["T"][-1] == pytest.approx(SWITCH_T, abs=0.1)
    assert low_pressure["P"][-1] == pytest.approx(SWITCH_P, abs=0.1)
    assert np.min(low_pressure["T"]) > SWITCH_T - 0.1


def test_from_dsp_skips_crossing_with_different_main_phases(lines):
    """Only the crossing where the main phases agree starts new lines."""
    model, z, low_pressure, b3 = lines

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        dsps, locs_1, locs_2 = model.phase_envelope_pt_from_dsp(
            z, b3, low_pressure
        )
    messages = [str(w.message) for w in caught]
    assert len(dsps) == len(locs_1) == len(locs_2) == 1
    assert b3["T"][locs_1[0]] == pytest.approx(DSP_T, abs=TOL_T)
    assert b3["P"][locs_1[0]] == pytest.approx(DSP_P, abs=TOL_P)
    assert len(messages) == 1
    assert "main phases differ" in messages[0]
    assert f"{FALSE_T:.2f}" in messages[0]

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        unchecked, _, _ = model.phase_envelope_pt_from_dsp(
            z, b3, low_pressure, main_phase_tol=None, max_points=5
        )
    assert len(unchecked) == 2


TERMINAL_T = 263.6  # Where the four-phase line from the DSP ends [K]
TERMINAL_P = 29.1  # [bar]
CRITICAL_T_THREE_PHASE = 272.09  # Critical point of a three-phase line [K]
CRITICAL_T_B3 = 309.92  # Critical point of B3 [K]
LOW_T = 201  # Lines that reach the 200 K limit [K]
LOW_P = 0.01  # Lines that go to low pressure [bar]


def test_lines_from_a_terminal_dsp(lines):
    """Lines that meet where a four-phase line ends at a DSP.

    The four-phase line from the DSP (B3 main phases first in the native
    test: ``b4(1, 2)``) ends at ~263.6 K / 29.1 bar where the third phase
    of B3 vanishes. Values from ``test_phase_diagram_oil_b71.f90``.
    """
    model, z, low_pressure, b3 = lines
    dsps, _, _ = model.phase_envelope_pt_from_dsp(z, b3, low_pressure)
    four_phase = dsps[0][1]
    assert four_phase.end_status == EnvelopeStatus.PHASE_FRACTION_LIMIT

    ends = model.phase_envelope_pt_from_terminal_dsp(z, four_phase)
    assert ends["T"] == pytest.approx(TERMINAL_T, abs=TOL_T)
    assert ends["P"] == pytest.approx(TERMINAL_P, abs=TOL_P)

    swapped = ends["swapped"]
    up, down = ends["without_vanishing"]
    b3_again, _ = ends["vanishing_incipient"]
    for env in [swapped, up, down, *ends["vanishing_incipient"]]:
        assert env["T"][0] == pytest.approx(ends["T"], abs=0.1)
        assert env["P"][0] == pytest.approx(ends["P"], abs=0.1)

    assert swapped.number_of_phases == four_phase.number_of_phases
    assert np.min(swapped["T"]) < LOW_T

    assert up.number_of_phases == four_phase.number_of_phases - 1
    assert up.critical_temperatures == pytest.approx(
        [CRITICAL_T_THREE_PHASE], abs=TOL_T
    )
    assert np.min(up["T"]) < LOW_T
    assert np.min(down["P"]) < LOW_P

    # The other three-phase line through the DSP is B3 itself.
    assert b3_again.critical_temperatures == pytest.approx(
        [CRITICAL_T_B3], abs=TOL_T
    )


def test_terminal_dsp_needs_a_vanishing_phase(lines):
    model, z, low_pressure, _ = lines
    with pytest.raises(ValueError, match="PHASE_FRACTION_LIMIT"):
        model.phase_envelope_pt_from_terminal_dsp(z, low_pressure)
