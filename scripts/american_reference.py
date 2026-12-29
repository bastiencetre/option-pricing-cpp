"""Reference prices of American options, from a binomial tree instead of a differential equation.

The tree is that of Leisen and Reimer (1996), whose error decreases smoothly with the number of
steps. The error of the American price is of order 1 / steps: two trees are combined to cancel it.

    python scripts/american_reference.py
"""

from multiprocessing import Pool

import numpy as np

# type, spot, strike, rate, dividend, volatility, maturity
CASES = [
    ("put", 50.0, 50.0, 0.10, 0.0, 0.40, 5 / 12),  # Hull
    ("put", 36.0, 40.0, 0.06, 0.0, 0.20, 1.0),  # first case of Longstaff and Schwartz (2001)
    ("put", 44.0, 40.0, 0.06, 0.0, 0.40, 2.0),
    ("put", 100.0, 100.0, 0.05, 0.03, 0.25, 1.0),
    ("call", 100.0, 100.0, 0.03, 0.07, 0.30, 1.0),
    ("put", 100.0, 100.0, -0.01, -0.03, 0.08, 5.0),  # negative rates: exercise between two spots
    ("put", 35.0, 100.0, -0.01, -0.03, 0.08, 5.0),  # below the lower one, waiting is better
]


def peizer_pratt(z, n):
    return 0.5 + np.sign(z) * 0.5 * np.sqrt(
        1 - np.exp(-((z / (n + 1 / 3 + 0.1 / (n + 1))) ** 2) * (n + 1 / 6))
    )


def tree(kind, spot, strike, rate, dividend, vol, maturity, steps):
    dt = maturity / steps
    stdev = vol * np.sqrt(maturity)
    d1 = (np.log(spot / strike) + (rate - dividend + vol**2 / 2) * maturity) / stdev
    p = peizer_pratt(d1 - stdev, steps)
    growth = np.exp((rate - dividend) * dt)
    up = growth * peizer_pratt(d1, steps) / p
    down = (growth - p * up) / (1 - p)
    sign = 1 if kind == "call" else -1

    def payoff(level):
        k = np.arange(level + 1)
        return np.maximum(sign * (spot * up**k * down ** (level - k) - strike), 0)

    value = payoff(steps)
    discount = np.exp(-rate * dt)
    for level in range(steps - 1, -1, -1):
        value = np.maximum(discount * (p * value[1:] + (1 - p) * value[:-1]), payoff(level))
    return value[0]


def reference(case):
    coarse, fine, finest = (tree(*case, steps) for steps in (2501, 5001, 10001))
    return case, 2 * fine - coarse, 2 * finest - fine


if __name__ == "__main__":
    with Pool(5) as pool:
        for case, first, second in pool.imap(reference, CASES):
            print(*case, f": {second:.6f}  (change since the previous extrapolation: {second - first:.1e})")
