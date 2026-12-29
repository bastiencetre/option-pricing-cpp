"""Monte Carlo: convergence in 1 / sqrt(paths) and gain of the variance reduction methods."""

import numpy as np
from common import AQUA, BLUE, ORANGE, plt, reference_line, save, table

import option_pricing as op

OPTION = dict(kind="call", spot=100.0, strike=100.0, maturity=1.0, rate=0.05, vol=0.2)
ASIAN_REFERENCE = 6.156040766433  # scripts/asian_reference.py
METHODS = {
    "independent draws": (dict(), BLUE),
    "antithetic draws": (dict(antithetic=True), ORANGE),
    "control variate": (dict(control_variate=True), AQUA),
}
PATHS = [2**k for k in range(8, 17)]
SEEDS = range(200)


def true_error(pricer, exact, paths, **method):
    """Root mean square of the actual error over independent runs, not the reported one."""
    errors = [pricer(**OPTION, paths=paths, seed=seed, **method).value - exact for seed in SEEDS]
    return np.sqrt(np.mean(np.square(errors)))


exact = float(op.price(**OPTION))
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.9), sharey=True)
slopes, rows = [], []
for ax, pricer, truth, title in (
    (axes[0], op.mc_price, exact, "European call"),
    (axes[1], op.mc_asian_price, ASIAN_REFERENCE, "Asian call, 12 monthly observations"),
):
    base = None
    for name, (method, color) in METHODS.items():
        errors = [true_error(pricer, truth, n, **method) for n in PATHS]
        slope = np.polyfit(np.log(PATHS), np.log(errors), 1)[0]
        ax.loglog(PATHS, errors, "o-", color=color, label=name)
        estimate = pricer(**OPTION, paths=1_000_000, seed=1, **method)
        base = base or estimate.std_error
        rows.append((title.split(",")[0], name, f"{estimate.value:.5f}", f"{estimate.std_error:.5f}",
                     f"{(base / estimate.std_error) ** 2:.1f}", f"{slope:.2f}"))
        if name == "independent draws":
            guide = errors[0] * np.sqrt(PATHS[0] / np.array(PATHS, dtype=float))
    reference_line(ax, PATHS, guide * 1.35, "slope $-1/2$")
    ax.set_title(title)
    ax.set_xlabel("simulated payoffs")
axes[0].set_ylabel("true error (RMS over 200 runs)")
axes[0].legend(loc="lower left")
save(fig, "monte_carlo")
table("monte_carlo", ("option", "method", "price, 1M payoffs", "standard error",
                      "variance divided by", "measured slope"), rows)
print(f"exact European price {exact:.5f}, Asian reference {ASIAN_REFERENCE:.5f}")
