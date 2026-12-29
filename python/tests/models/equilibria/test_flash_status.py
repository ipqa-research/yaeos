"""How a flash ended: ``status``, its warnings, and the failed results."""

import warnings

import numpy as np
import pytest

import yaeos
from yaeos import FlashStatus

Z = [0.4, 0.6]
PRESSURE = 60.0  # [bar], two phases at TEMPERATURE
TEMPERATURE = 294.0  # [K]


@pytest.fixture
def model():
    """Methane + n-butane."""
    return yaeos.PengRobinson76(
        [190.564, 425.12], [45.99, 37.96], [0.0115478, 0.200164]
    )


@pytest.fixture
def ge_model():
    """NRTL model of two almost immiscible liquids."""
    a = np.array([[0.0, 5.0], [5.0, 0.0]])
    c = np.array([[0.0, 0.3], [0.3, 0.0]])
    return yaeos.NRTL(a, np.zeros((2, 2)), c)


def assert_failed(result, status):
    assert result["status"] is status
    assert result["beta"] == -1
    if "Vx" in result:
        assert np.isnan(result["Vx"])
        assert np.isnan(result["Vy"])


def test_values_mirror_fortran():
    assert [s.value for s in FlashStatus] == list(range(6))
    assert FlashStatus(1) is FlashStatus.SPLIT


@pytest.mark.filterwarnings("error")
def test_flash_pt_without_warnings(model):
    """The results of single-phase feeds are not reported as a problem."""
    split = model.flash_pt(Z, PRESSURE, TEMPERATURE)
    assert split["status"] is FlashStatus.SPLIT
    assert 0 < split["beta"] < 1

    assert_failed(model.flash_pt(Z, 5.0, 500.0), FlashStatus.TRIVIAL)
    assert_failed(model.flash_pt([0.3, 0.7], 3.0, 300.0), FlashStatus.NO_SPLIT)


def test_flash_pt_not_converged(model):
    with pytest.warns(RuntimeWarning, match="flash_pt .*not converged"):
        result = model.flash_pt([0.45, 0.55], 47.8, 382.4)
    assert_failed(result, FlashStatus.NOT_CONVERGED)


def test_flash_pt_nan(model):
    with pytest.warns(RuntimeWarning, match="flash_pt .*NaN"):
        result = model.flash_pt(Z, PRESSURE, TEMPERATURE, k0=[np.nan, 1.0])
    assert result["status"] is FlashStatus.NUMERICAL_ERROR
    assert np.isnan(result["beta"])


def test_flash_vt(model):
    split = model.flash_vt(Z, 0.3, TEMPERATURE)
    assert split["status"] is FlashStatus.SPLIT

    assert_failed(model.flash_vt(Z, 8.0, 500.0), FlashStatus.TRIVIAL)

    with pytest.warns(RuntimeWarning, match="flash_vt .*NaN"):
        result = model.flash_vt(Z, 0.3, TEMPERATURE, k0=[np.nan, 1.0])
    assert result["status"] is FlashStatus.NUMERICAL_ERROR


def test_flash_pt_second_order(model):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        split = model.flash_pt_second_order(Z, PRESSURE, TEMPERATURE)
        trivial = model.flash_pt_second_order(
            Z, PRESSURE, TEMPERATURE, k0=[1.0, 1.0]
        )
        vapor = model.flash_pt_second_order(Z, 5.0, 500.0)
        liquid = model.flash_pt_second_order(Z, 190.0, 250.0)

    assert split["status"] is FlashStatus.SPLIT
    assert_failed(trivial, FlashStatus.TRIVIAL)
    assert_failed(vapor, FlashStatus.NO_SPLIT)
    assert_failed(liquid, FlashStatus.NO_SPLIT)

    with pytest.warns(RuntimeWarning, match="not converged"):
        result = model.flash_pt_second_order(
            Z, PRESSURE, TEMPERATURE, max_iters=0
        )
    assert_failed(result, FlashStatus.NOT_CONVERGED)


@pytest.mark.parametrize("method", ["flash_t", "flash_t_second_order"])
def test_ge_flashes(ge_model, method):
    flash = getattr(ge_model, method)
    z = [0.3, 0.7]

    assert flash(z, 300.0)["status"] is FlashStatus.SPLIT
    assert_failed(flash(z, 300.0, k0=[1.0, 1.0]), FlashStatus.TRIVIAL)

    with pytest.warns(RuntimeWarning, match=f"{method} .*NaN"):
        result = flash(z, np.nan, k0=[5.0, 0.1])
    assert_failed(result, FlashStatus.NUMERICAL_ERROR)


@pytest.mark.parametrize("parallel", [False, True])
def test_flash_pt_grid(model, parallel):
    """One status per point, and consistent with the other results."""
    values = np.array([20.0, 60.0, 294.0, 400.0])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        grid = model.flash_pt_grid(Z, values, values, parallel=parallel)

    status = grid["status"]
    assert status.shape == grid["beta"].shape == (4, 4)
    assert FlashStatus.SPLIT in status
    assert FlashStatus.TRIVIAL in status

    split = status == FlashStatus.SPLIT
    assert np.all((grid["beta"][split] > 0) & (grid["beta"][split] < 1))
    failed = np.isin(status, [FlashStatus.TRIVIAL, FlashStatus.NO_SPLIT])
    assert np.all(grid["beta"][failed] == -1)
    assert np.all(np.isnan(grid["Vx"][failed]))

    problems = np.isin(
        status, [FlashStatus.NOT_CONVERGED, FlashStatus.NUMERICAL_ERROR]
    )
    assert len(caught) == int(problems.any())
