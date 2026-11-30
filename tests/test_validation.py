import numpy as np
import pytest

from enzyme_kinetics_fitter import (
    fit_michaelis_menten,
    michaelis_menten,
    validate_kinetics_data,
)


def test_validate_accepts_good_data():
    S = np.array([0.5, 1.0, 2.0, 4.0])
    v = np.array([1.0, 2.0, 3.0, 4.0])
    validate_kinetics_data(S, v)  # should not raise


def test_validate_rejects_negative_substrate():
    S = np.array([0.5, -1.0, 2.0, 4.0])
    v = np.array([1.0, 2.0, 3.0, 4.0])
    with pytest.raises(ValueError, match="must be positive"):
        validate_kinetics_data(S, v)


def test_validate_rejects_zero_substrate():
    S = np.array([0.0, 1.0, 2.0, 4.0])
    v = np.array([1.0, 2.0, 3.0, 4.0])
    with pytest.raises(ValueError, match="must be positive"):
        validate_kinetics_data(S, v)


def test_validate_rejects_nan_substrate():
    S = np.array([0.5, np.nan, 2.0, 4.0])
    v = np.array([1.0, 2.0, 3.0, 4.0])
    with pytest.raises(ValueError, match="non-finite"):
        validate_kinetics_data(S, v)


def test_validate_rejects_inf_velocity():
    S = np.array([0.5, 1.0, 2.0, 4.0])
    v = np.array([1.0, np.inf, 3.0, 4.0])
    with pytest.raises(ValueError, match="non-finite"):
        validate_kinetics_data(S, v)


def test_validate_rejects_too_few_points():
    S = np.array([1.0, 2.0])
    v = np.array([1.0, 2.0])
    with pytest.raises(ValueError, match="Not enough valid data points"):
        validate_kinetics_data(S, v)


def test_validate_rejects_shape_mismatch():
    S = np.array([1.0, 2.0, 3.0])
    v = np.array([1.0, 2.0])
    with pytest.raises(ValueError, match="same shape"):
        validate_kinetics_data(S, v)


def test_fit_rejects_negative_substrate():
    S = np.array([0.5, -1.0, 2.0, 4.0])
    v = np.array([1.0, 2.0, 3.0, 4.0])
    with pytest.raises(ValueError, match="must be positive"):
        fit_michaelis_menten(S, v)


def test_fit_recovers_known_parameters():
    Vmax_true = 12.0
    Km_true = 3.0
    S = np.array([0.5, 1.0, 2.0, 4.0, 8.0, 16.0])
    v = michaelis_menten(S, Vmax_true, Km_true)

    fit = fit_michaelis_menten(S, v)

    assert fit.Vmax == pytest.approx(Vmax_true, rel=1e-4)
    assert fit.Km == pytest.approx(Km_true, rel=1e-4)
    assert fit.r_squared == pytest.approx(1.0, rel=1e-4)
