import pytest
import numpy as np
import pandas as pd
from enzyme_kinetics_fitter import fit_michaelis_menten, michaelis_menten

def test_michaelis_menten_equation():
    """Test the Michaelis-Menten function calculation."""
    Vmax = 10.0
    Km = 2.0
    S = 2.0
    # v = (10 * 2) / (2 + 2) = 20 / 4 = 5
    assert michaelis_menten(S, Vmax, Km) == 5.0

def test_fit_perfect_data():
    """Test fitting on perfect synthetic data."""
    Vmax_true = 10.0
    Km_true = 2.0
    S = np.array([0.5, 1.0, 2.0, 4.0, 8.0, 16.0])
    v = michaelis_menten(S, Vmax_true, Km_true)
    
    fit = fit_michaelis_menten(S, v)
    
    assert fit.Vmax == pytest.approx(Vmax_true, rel=1e-4)
    assert fit.Km == pytest.approx(Km_true, rel=1e-4)
    assert fit.r_squared == pytest.approx(1.0, rel=1e-4)

def test_fit_noisy_data():
    """Test fitting on slightly noisy data."""
    Vmax_true = 10.0
    Km_true = 2.0
    S = np.array([0.5, 1.0, 2.0, 4.0, 8.0])
    v = michaelis_menten(S, Vmax_true, Km_true)
    # Add small noise
    v[0] += 0.1
    v[-1] -= 0.1
    
    fit = fit_michaelis_menten(S, v)
    
    # Should still be reasonably close
    assert fit.Vmax == pytest.approx(Vmax_true, rel=0.2)
    assert fit.Km == pytest.approx(Km_true, rel=0.2)

def test_insufficient_data():
    """Test that fitting raises error with too few points."""
    S = np.array([1.0, 2.0])
    v = np.array([0.5, 0.8])
    
    with pytest.raises(ValueError, match="Not enough valid data points"):
        fit_michaelis_menten(S, v)

def test_nan_handling():
    """Test that NaNs are filtered out."""
    S = np.array([1.0, 2.0, 3.0, np.nan])
    v = np.array([0.5, 0.8, 1.0, 0.5])
    
    # Should not raise error if enough valid points remain
    fit = fit_michaelis_menten(S, v)
    assert fit.Vmax > 0
