"""Finite differences: order of the schemes, effect of the kink of the payoff, American options."""

import numpy as np
from common import AQUA, BLUE, ORANGE, plt, reference_line, save, table

import option_pricing as op

OPTION = dict(kind="call", spot=100.0, strike=100.0, maturity=1.0, rate=0.05, vol=0.2)
SCHEMES = {
    "implicit Euler": (dict(scheme="implicit"), BLUE),
    "Crank-Nicolson": (dict(smoothing_steps=0), ORANGE),
    "Crank-Nicolson, smoothed start": (dict(smoothing_steps=2), AQUA),
}
SPACE_STEPS = np.array([100, 200, 400, 800, 1600])

exact_price = float(op.price(**OPTION))
exact_gamma = float(op.greeks(**OPTION)["gamma"])
fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.9))
rows = []
for name, (scheme, color) in SCHEMES.items():
    # Few time steps on purpose: ten times fewer than space steps.
    solutions = [op.fd_solve(**OPTION, space_steps=int(m), time_steps=int(m) // 10, **scheme)
                 for m in SPACE_STEPS]
    price = [abs(s.price(100.0) - exact_price) for s in solutions]
    gamma = [abs(s.gamma(100.0) - exact_gamma) for s in solutions]
    axes[0].loglog(SPACE_STEPS, price, "o-", color=color, label=name)
    axes[1].loglog(SPACE_STEPS, gamma, "o-", color=color, label=name)
    rows.append((name, *(f"{e:.1e}" for e in price[1::2]), f"{np.log2(price[-2] / price[-1]):.2f}",
                 *(f"{e:.1e}" for e in gamma[1::2]), f"{np.log2(gamma[-2] / gamma[-1]):.2f}"))
smoothed = np.array([abs(op.fd_solve(**OPTION, space_steps=int(m), time_steps=int(m) // 10).price(100.0)
                         - exact_price) for m in SPACE_STEPS])
reference_line(axes[0], SPACE_STEPS, 0.45 * smoothed[0] * (SPACE_STEPS[0] / SPACE_STEPS) ** 2, "slope $-2$")
axes[0].set_title("Error on the price")
axes[1].set_title("Error on gamma")
axes[0].legend(loc="lower left", fontsize=8.5)
for ax in axes[:2]:
    ax.set_xlabel("space steps (10 per time step)")
    ax.set_xticks(SPACE_STEPS, [str(m) for m in SPACE_STEPS])
    ax.minorticks_off()

spots = np.linspace(92, 108, 1500)
settings = dict(space_steps=400, time_steps=40)
axes[2].plot(spots, op.fd_solve(**OPTION, **settings, smoothing_steps=0).gamma(spots), color=ORANGE,
             label="Crank-Nicolson")
axes[2].plot(spots, op.fd_solve(**OPTION, **settings).gamma(spots), color=AQUA,
             label="smoothed start")
axes[2].set_title("Gamma near the strike, 400 x 40 steps")
axes[2].set_xlabel("spot")
axes[2].legend(loc="upper right", fontsize=8.5)
save(fig, "finite_differences")
table("finite_differences",
      ("scheme", "price error, 200", "800", "order", "gamma error, 200", "800", "order"), rows)

# References: scripts/american_reference.py (binomial trees).
AMERICAN = [
    ("put", 50.0, 50.0, 5 / 12, 0.10, 0.40, 0.0, 4.284216),
    ("put", 36.0, 40.0, 1.0, 0.06, 0.20, 0.0, 4.486672),
    ("put", 100.0, 100.0, 1.0, 0.05, 0.25, 0.03, 8.882702),
    ("call", 100.0, 100.0, 1.0, 0.03, 0.30, 0.07, 10.040503),
]
rows = []
for *option, reference in AMERICAN:
    spot = option[1]
    american = op.fd_solve(*option, exercise="american", space_steps=1000, time_steps=1000).price(spot)
    kind, s, k, t, r, v, q = option
    rows.append((kind, f"{s:g}", f"{k:g}", f"{t:.3g}", f"{r:.0%}", f"{q:.0%}", f"{v:.0%}",
                 f"{float(op.price(*option)):.4f}", f"{american:.4f}", f"{reference:.4f}",
                 f"{abs(american - reference):.0e}"))
table("american", ("type", "S", "K", "T", "r", "q", "vol", "European", "American", "binomial tree",
                   "difference"), rows)

# Explicit scheme with 100 space steps: stable as long as dt vol^2 / dx^2 <= 1.
half_width = 6 * 0.2 + abs(0.05 - 0.2**2 / 2)
dx = 2 * half_width / 100
rows = []
for ratio in (0.5, 0.95, 1.05, 1.2):
    steps = int(np.ceil(0.2**2 / (ratio * dx**2)))
    error = abs(op.fd_solve(**OPTION, space_steps=100, time_steps=steps, scheme="explicit").price(100.0)
                - exact_price)
    rows.append((f"{0.2**2 / dx**2 / steps:.3f}", steps, f"{error:.1e}"))
table("explicit_stability", ("dt vol^2 / dx^2", "time steps", "error on the price"), rows)
