"""Reference price of the arithmetic Asian call, without any simulation.

With X_i the log-return over period i, the sum of the spots divided by S is e^X1 (1 + B_2), where
B_n = e^Xn and B_i = e^Xi (1 + B_{i+1}). The density of ln B_i follows from the density of
ln B_{i+1} by one numerical integration, from the last date back to the second. Given B_2, the
average is lognormal and the last expectation is a Black-Scholes price.

    python scripts/asian_reference.py
"""

from statistics import NormalDist

import numpy as np

cdf = np.vectorize(NormalDist().cdf)


def asian_call(spot, strike, rate, dividend, vol, maturity, observations, points):
    step = maturity / observations
    mean = (rate - dividend - vol**2 / 2) * step
    stdev = vol * np.sqrt(step)
    y = np.linspace(-1.5, np.log(observations) + 1.5, points)  # grid for ln B
    h = y[1] - y[0]

    def density(x):
        return np.exp(-0.5 * ((x - mean) / stdev) ** 2) / (stdev * np.sqrt(2 * np.pi))

    f = density(y)
    kernel = density(y[:, None] - np.logaddexp(0, y)[None, :]) * h
    for _ in range(observations - 2):
        f = kernel @ f

    # Average = a e^X1, with a = S (1 + B_2) / n.
    a = spot * (1 + np.exp(y)) / observations
    forward = a * np.exp(mean + stdev**2 / 2)
    d1 = (np.log(forward / strike) + stdev**2 / 2) / stdev
    value = forward * cdf(d1) - strike * cdf(d1 - stdev)
    return np.exp(-rate * maturity) * np.sum(value * f) * h


for points in (1000, 2000, 4000):
    price = asian_call(100.0, 100.0, 0.05, 0.0, 0.2, 1.0, 12, points)
    print(f"{points} points: {price:.12f}")
