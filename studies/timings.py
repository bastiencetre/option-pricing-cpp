"""Same computations in C++ and in vectorised NumPy, on one thread."""

import platform
import time

import numpy as np
from common import table
from scipy.special import ndtr

import option_pricing as op


def bs_price(sign, spot, strike, maturity, rate, vol):
    stdev = vol * np.sqrt(maturity)
    d1 = (np.log(spot / strike) + (rate + vol**2 / 2) * maturity) / stdev
    return sign * (spot * ndtr(sign * d1) - strike * np.exp(-rate * maturity) * ndtr(sign * (d1 - stdev)))


def bs_delta(spot, strike, maturity, rate, vol):
    return ndtr((np.log(spot / strike) + (rate + vol**2 / 2) * maturity) / (vol * np.sqrt(maturity)))


def mc_european(paths, spot=100.0, strike=100.0, maturity=1.0, rate=0.05, vol=0.2):
    z = np.random.default_rng(0).standard_normal(paths)
    terminal = spot * np.exp((rate - vol**2 / 2) * maturity + vol * np.sqrt(maturity) * z)
    payoff = np.exp(-rate * maturity) * np.maximum(terminal - strike, 0)
    return payoff.mean(), payoff.std() / np.sqrt(paths)


def mc_asian(paths, dates=12, spot=100.0, strike=100.0, maturity=1.0, rate=0.05, vol=0.2):
    dt = maturity / dates
    z = np.random.default_rng(0).standard_normal((paths, dates))
    logs = np.cumsum((rate - vol**2 / 2) * dt + vol * np.sqrt(dt) * z, axis=1)
    payoff = np.exp(-rate * maturity) * np.maximum(spot * np.exp(logs).mean(axis=1) - strike, 0)
    return payoff.mean(), payoff.std() / np.sqrt(paths)


def american_put(space_steps, time_steps, spot=36.0, strike=40.0, maturity=1.0, rate=0.06, vol=0.2):
    """Implicit Euler with the algorithm of Brennan and Schwartz. The recurrence over the nodes
    cannot be vectorised; the right-hand side and the pivots are computed once for all steps."""
    drift = rate - vol**2 / 2
    half = abs(np.log(spot / strike)) + 6 * vol * np.sqrt(maturity) + abs(drift) * maturity
    dx, dt = 2 * half / space_steps, maturity / time_steps
    spots = strike * np.exp((np.arange(space_steps + 1) - space_steps / 2) * dx)
    payoff = np.maximum(strike - spots, 0)
    down = dt * (vol**2 / (2 * dx**2) - drift / (2 * dx))
    up = dt * (vol**2 / (2 * dx**2) + drift / (2 * dx))
    centre = 1 + dt * (vol**2 / dx**2 + rate)
    pivots = [centre] * (space_steps + 1)
    for i in range(space_steps - 2, 0, -1):
        pivots[i] = centre - up * down / pivots[i + 1]
    floor, u = payoff.tolist(), payoff.tolist()
    for _ in range(time_steps):
        for i in range(space_steps - 2, 0, -1):
            u[i] += up / pivots[i + 1] * u[i + 1]
        for i in range(1, space_steps):
            u[i] = max((u[i] + down * u[i - 1]) / pivots[i], floor[i])
    return np.interp(spot, spots, u), 5e-3


def hedging(paths, dates, spot=100.0, strike=100.0, maturity=0.25, rate=0.02, vol=0.2):
    rng, dt = np.random.default_rng(0), maturity / dates
    s = np.full(paths, spot)
    cash = np.full(paths, bs_price(1, spot, strike, maturity, rate, vol))
    shares = np.zeros(paths)
    for i in range(dates):
        delta = bs_delta(s, strike, maturity - i * dt, rate, vol)
        cash -= (delta - shares) * s
        shares = delta
        s = s * np.exp((rate - vol**2 / 2) * dt + vol * np.sqrt(dt) * rng.standard_normal(paths))
        cash *= np.exp(rate * dt)
    pnl = np.exp(-rate * maturity) * (cash + shares * s - np.maximum(s - strike, 0))
    return pnl.std(), pnl.std() / np.sqrt(paths)


def best(function, repeats=7):
    times = []
    for _ in range(repeats):
        start = time.perf_counter()
        result = function()
        times.append(time.perf_counter() - start)
    return min(times), result


rng = np.random.default_rng(1)
n = 1_000_000
strikes, vols, maturities = rng.uniform(60, 150, n), rng.uniform(0.05, 0.8, n), rng.uniform(0.05, 3, n)
atm = ("call", 100.0, 100.0, 1.0, 0.05, 0.2)


def estimate(e):
    return e.value, e.std_error


def american_cpp():
    return op.fd_solve("put", 36.0, 40.0, 1.0, 0.06, 0.2, exercise="american", scheme="implicit",
                       space_steps=1000, time_steps=1000).price(36.0), 5e-3


def hedging_cpp():
    pnl = op.hedge_pnl("call", 100.0, 100.0, 0.25, 0.02, 0.2, 0.2, 0.2, drift=0.02, rebalancings=63,
                       paths=20_000)
    return pnl.std(), pnl.std() / np.sqrt(len(pnl))


TASKS = [
    ("Black-Scholes, 1M options",
     lambda: (bs_price(1, 100.0, strikes, maturities, 0.03, vols), 1e-11),
     lambda: (op.price("call", 100.0, strikes, maturities, 0.03, vols), 1e-11)),
    ("European Monte Carlo, 1M paths", lambda: mc_european(n), lambda: estimate(op.mc_price(*atm, paths=n))),
    ("Asian Monte Carlo, 200k paths x 12 dates", lambda: mc_asian(200_000),
     lambda: estimate(op.mc_asian_price(*atm, paths=200_000))),
    ("Delta hedging, 20k paths x 63 dates", lambda: hedging(20_000, 63), hedging_cpp),
    ("American put, 1000 x 1000 grid", lambda: american_put(1000, 1000), american_cpp),
]

rows = []
for name, numpy_version, cpp_version in TASKS:
    slow = name.startswith("American")
    numpy_time, (numpy_value, tolerance) = best(numpy_version, 3 if slow else 7)
    cpp_time, (cpp_value, _) = best(cpp_version)
    assert np.max(np.abs(numpy_value - cpp_value)) < 6 * tolerance, f"{name}: the results differ"
    rows.append((name, f"{1000 * numpy_time:.1f} ms", f"{1000 * cpp_time:.1f} ms", f"{numpy_time / cpp_time:.1f}x"))
table("timings", ("computation", "NumPy", "C++", "ratio"), rows)
print(platform.platform(), platform.processor(), "Python", platform.python_version(), "NumPy", np.__version__)
