"""The Python module against an independent NumPy / SciPy implementation."""

import numpy as np
import pytest
from scipy.special import ndtr

import option_pricing as op


def numpy_price(kind, spot, strike, maturity, rate, vol, dividend=0.0):
    sign = 1 if kind == "call" else -1
    stdev = vol * np.sqrt(maturity)
    d1 = (np.log(spot / strike) + (rate - dividend + vol**2 / 2) * maturity) / stdev
    return sign * (
        spot * np.exp(-dividend * maturity) * ndtr(sign * d1)
        - strike * np.exp(-rate * maturity) * ndtr(sign * (d1 - stdev))
    )


@pytest.mark.parametrize("kind", ["call", "put"])
def test_price_is_vectorised_and_matches_numpy(kind):
    spot = np.linspace(60, 150, 40)[:, None]
    vol = np.linspace(0.05, 0.8, 30)[None, :]
    result = op.price(kind, spot, 100.0, 0.7, 0.03, vol, 0.01)
    assert result.shape == (40, 30)
    np.testing.assert_allclose(result, numpy_price(kind, spot, 100.0, 0.7, 0.03, vol, 0.01), atol=1e-12)


def test_scalars_give_a_number():
    assert op.price("call", 42, 40, 0.5, 0.10, 0.20) == pytest.approx(4.7594, abs=1e-4)


def test_greeks():
    spot = np.array([90.0, 100.0, 110.0])
    greeks = op.greeks("put", spot, 100.0, 0.5, 0.03, 0.25)
    assert set(greeks) == {"delta", "gamma", "vega", "theta", "rho"}
    h = 1e-3
    price = lambda s: op.price("put", s, 100.0, 0.5, 0.03, 0.25)
    np.testing.assert_allclose(greeks["delta"], (price(spot + h) - price(spot - h)) / (2 * h), atol=1e-8)


def test_implied_vol_round_trip_and_missing_values():
    vol = np.array([0.1, 0.2, 0.5])
    prices = op.price("call", 100.0, 110.0, 1.0, 0.02, vol)
    np.testing.assert_allclose(op.implied_vol("call", prices, 100.0, 110.0, 1.0, 0.02), vol, rtol=1e-10)
    assert np.isnan(op.implied_vol("call", [-1.0, 200.0], 100.0, 110.0, 1.0, 0.02)).all()


def test_monte_carlo():
    exact = op.price("call", 100.0, 100.0, 1.0, 0.05, 0.2)
    estimate = op.mc_price("call", 100.0, 100.0, 1.0, 0.05, 0.2, control_variate=True)
    assert abs(estimate.value - exact) < 4 * estimate.std_error
    asian = op.mc_asian_price("call", 100.0, 100.0, 1.0, 0.05, 0.2, control_variate=True)
    assert abs(asian.value - 6.156040766433) < 4 * asian.std_error


def test_finite_differences():
    solution = op.fd_solve("put", 36.0, 40.0, 1.0, 0.06, 0.2, exercise="american")
    assert solution.price(36.0) == pytest.approx(4.4867, abs=1e-3)
    assert solution.gamma(np.array([36.0, 40.0])).shape == (2,)


def test_hedging():
    pnl = op.hedge_pnl("call", 100.0, 100.0, 0.25, 0.0, 0.2, 0.2, 0.2, rebalancings=63, paths=5000)
    assert pnl.shape == (5000,)
    assert abs(pnl.mean()) < 4 * pnl.std() / np.sqrt(5000)


def test_errors_become_python_exceptions():
    with pytest.raises(ValueError, match="strike"):
        op.price("call", 100.0, -1.0, 1.0, 0.05, 0.2)
    with pytest.raises(ValueError, match="kind"):
        op.price("straddle", 100.0, 100.0, 1.0, 0.05, 0.2)
