"""The df table of an envelope: columns and values."""

import numpy as np

import yaeos


def test_pt_envelope_df_layout_and_values():
    """PTEnvelope.df has T, P, x_i^j, w_i (per component) and beta^j,
    equal to the envelope's arrays, and is built once (cached)."""
    model = yaeos.PengRobinson76(
        [190.564, 425.12], [45.99, 37.96], [0.0115478, 0.200164]
    )
    z = np.array([0.6, 0.4])
    env = model.phase_envelope_pt(z, kind="bubble", t0=150, p0=1)
    df = env.df

    assert list(df.columns) == [
        "T",
        "P",
        "x_1^1",
        "w_1",
        "x_2^1",
        "w_2",
        "beta^1",
    ]
    assert len(df) == len(env.temperatures) > 10
    np.testing.assert_array_equal(df["T"], env.temperatures)
    np.testing.assert_array_equal(df["P"], env.pressures)
    for i in range(2):
        np.testing.assert_array_equal(
            df[f"x_{i + 1}^1"], env.main_phases_compositions[:, 0, i]
        )
        np.testing.assert_array_equal(
            df[f"w_{i + 1}"], env.reference_phase_compositions[:, i]
        )
    np.testing.assert_array_equal(
        df["beta^1"], env.main_phases_molar_fractions[:, 0]
    )
    assert env.df is df
