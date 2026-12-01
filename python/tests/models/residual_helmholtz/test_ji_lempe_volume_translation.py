"""Tests for the Ji–Lempe Python interface."""

import gc

import numpy as np

import pytest

from yaeos import (
    AlphaSoave,
    JiLempeVolumeTranslation,
    PCSAFT,
    PengRobinson76,
    QMR,
)
from yaeos.constants import R
from yaeos.core import ArModel
from yaeos.lib import yaeos_c

TC = np.array([190.564, 305.32])
PC = np.array([45.99, 48.72])
OMEGA = np.array([0.0115, 0.0995])
VC = np.array([0.099, 0.148])
ETA = np.array([5.5, 3.8])
GAMMA = np.array([1.95, 1.47])


def make_base():
    """Construct a binary cubic EOS."""
    return PengRobinson76(TC, PC, OMEGA)


def test_corresponding_states():
    """Check the Python constructor against the published correlation."""
    base = make_base()
    model = JiLempeVolumeTranslation(base, VC, ETA, GAMMA)
    n = np.array([1.5, 0.7])
    temperature = 400.0
    volume = 0.8

    # The model obtains each critical shift from the pure base EOS.
    base_critical_volumes = np.array(
        [
            base.volume(np.eye(2)[i], PC[i], TC[i], root="stable")
            for i in range(2)
        ]
    )
    kappa = 0.37464 + 1.54226 * OMEGA - 0.26993 * OMEGA**2
    tr = temperature / TC
    alpha = (1 + kappa * (1 - np.sqrt(tr))) ** 2
    shifts = (
        (base_critical_volumes - VC)
        * 0.35
        / (0.35 + ETA * np.abs(alpha - tr) ** GAMMA)
    )
    base_volume = volume + n @ shifts

    assert isinstance(model, ArModel)
    assert model.size() == 2
    assert model.pressure(n, volume, temperature) == pytest.approx(
        base.pressure(n, base_volume, temperature), rel=1e-12
    )

    expected = base.helmholtz_residual_vt(n, base_volume, temperature)
    expected += n.sum() * R * temperature * np.log(volume / base_volume)
    assert model.helmholtz_residual_vt(
        n, volume, temperature
    ) == pytest.approx(expected, rel=1e-12, abs=1e-12)

    shifted_volume = model.volume(n, 1.0, temperature, root="vapor")
    assert shifted_volume == pytest.approx(
        base.volume(n, 1.0, temperature, root="vapor") - n @ shifts,
        rel=1e-12,
    )


def test_individual_helmholtz_outputs():
    """Individual optional derivative buffers agree with a combined call."""
    model = JiLempeVolumeTranslation(make_base(), VC, ETA, GAMMA)
    options = ["dt", "dv", "dn", "dtv", "dv2", "dt2", "dvn", "dtn", "dn2"]
    energy, combined = model.helmholtz_residual_vt(
        [1.5, 0.7], 0.8, 400.0, **{name: True for name in options}
    )

    for name in options:
        value, individual = model.helmholtz_residual_vt(
            [1.5, 0.7], 0.8, 400.0, **{name: True}
        )
        assert value == pytest.approx(energy)
        np.testing.assert_allclose(individual[name], combined[name])
        assert all(
            individual[other] is None for other in options if other != name
        )

    assert combined["dn"].shape == (2,)
    assert combined["dn2"].shape == (2, 2)


def test_copy_and_registry_lifetime():
    """The translated model owns a copy of its parameters and base EOS."""
    base = make_base()
    vc = VC.copy()
    eta = ETA.copy()
    gamma = GAMMA.copy()
    model = JiLempeVolumeTranslation(base, vc, eta, gamma)
    expected = model.pressure([1.5, 0.7], 0.8, 400.0)

    vc[:] = 1
    eta[:] = 0
    gamma[:] = 3
    base.set_mixrule(
        QMR(kij=[[0.0, 0.4], [0.4, 0.0]], lij=[[0.0, 0.0], [0.0, 0.0]])
    )
    del base
    gc.collect()

    assert model.pressure([1.5, 0.7], 0.8, 400.0) == pytest.approx(expected)
    np.testing.assert_array_equal(model.vc, VC)
    assert not model.eta.flags.writeable

    for _ in range(10):
        temporary = JiLempeVolumeTranslation(make_base(), VC, ETA, GAMMA)
        assert temporary.pressure([1.5, 0.7], 0.8, 400.0) > 0
        del temporary

    assert model.pressure([1.5, 0.7], 0.8, 400.0) == pytest.approx(expected)


def test_configured_alpha_is_copied():
    """The native copy retains the alpha configured at construction."""
    base = make_base()
    default_model = JiLempeVolumeTranslation(base, VC, ETA, GAMMA)
    base.set_alpha(AlphaSoave([0.9, 1.1]))
    model = JiLempeVolumeTranslation(base, VC, ETA, GAMMA)

    expected = model.pressure([1.5, 0.7], 0.8, 400.0)
    assert (
        abs(expected - default_model.pressure([1.5, 0.7], 0.8, 400.0)) > 1e-3
    )

    base.set_alpha(AlphaSoave([0.1, 0.2]))
    assert model.pressure([1.5, 0.7], 0.8, 400.0) == pytest.approx(expected)
    assert "set_alpha" in model._model_params_as_str()


@pytest.mark.parametrize(
    "vc, eta, gamma",
    [
        ([], ETA, GAMMA),
        ([[0.1, 0.2]], ETA, GAMMA),
        ([0.0, 0.2], ETA, GAMMA),
        ([np.nan, 0.2], ETA, GAMMA),
        (VC, [-1, 1], GAMMA),
        (VC, ETA, [1, 0]),
        (VC, ETA, [1, np.inf]),
    ],
)
def test_invalid_parameters(vc, eta, gamma):
    """Reject malformed or physically invalid arrays before calling Fortran."""
    with pytest.raises(ValueError):
        JiLempeVolumeTranslation(make_base(), vc, eta, gamma)


def test_non_cubic_base_is_rejected():
    """Only a cubic model provides the required alpha function."""
    with pytest.raises(TypeError):
        JiLempeVolumeTranslation(object(), VC, ETA, GAMMA)

    non_cubic = PCSAFT(
        m=[1.0, 1.0], sigma=[3.0, 3.0], epsilon_k=[150.0, 150.0]
    )
    with pytest.raises(TypeError):
        JiLempeVolumeTranslation(non_cubic, VC, ETA, GAMMA)

    # A direct wrapper call with a registered non-cubic handle is also safe.
    assert (
        yaeos_c.ji_lempe_volume_translation(non_cubic.id, VC, ETA, GAMMA) == 0
    )
