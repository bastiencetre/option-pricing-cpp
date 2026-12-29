"""Delta hedging of a sold call: rebalancing frequency, transaction costs, wrong volatility."""

import numpy as np
from common import AQUA, BLUE, MUTED, ORANGE, plt, reference_line, save, table

import option_pricing as op

# At-the-money call, 3 months (63 trading days), sold at 20 % volatility.
CONTRACT = dict(kind="call", spot=100.0, strike=100.0, maturity=0.25, rate=0.02)
SOLD_AT = 0.20
COST = 0.0005  # 5 basis points of the amount traded
PATHS = 20_000
PREMIUM = float(op.price(**CONTRACT, vol=SOLD_AT))
VEGA = float(op.greeks(**CONTRACT, vol=SOLD_AT)["vega"])


def simulate(rebalancings, realized=SOLD_AT, hedge=SOLD_AT, cost=0.0, drift=0.08):
    return op.hedge_pnl(**CONTRACT, implied_vol=SOLD_AT, hedge_vol=hedge, realized_vol=realized,
                        drift=drift, cost=cost, rebalancings=rebalancings, paths=PATHS)


def shortfall(pnl):
    return np.sort(pnl)[: len(pnl) // 20].mean()


fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.0))

ax = axes[0]
bins = np.linspace(-8, 8, 161)
for days, color, label in ((21, BLUE, "every month"), (5, ORANGE, "every week"), (1, AQUA, "every day")):
    pnl = simulate(63 // days)
    ax.hist(pnl, bins, density=True, histtype="step", color=color, linewidth=2,
            label=f"{label}: std {pnl.std():.2f}")
ax.set_title("P&L distribution, no cost")
ax.set_xlabel(f"P&L of the seller (premium received: {PREMIUM:.2f})")
ax.set_yticks([])
ax.set_xlim(-4, 4)
ax.legend(loc="upper left", fontsize=8.5)

ax = axes[1]
dates = np.array([3, 6, 13, 32, 63, 126, 252, 504, 1008])
free = [simulate(int(n)) for n in dates]
costly = [simulate(int(n), cost=COST) for n in dates]
theory = np.sqrt(np.pi / 4) * VEGA * SOLD_AT / np.sqrt(dates)
ax.semilogx(dates, [p.std() for p in free], "o-", color=BLUE, label="risk: std of the P&L")
# Same draws with and without cost: the difference is exactly the cost paid on each path.
costs = [(f - c).mean() for f, c in zip(free, costly)]
ax.semilogx(dates, costs, "o-", color=ORANGE, label="mean cost at 5 bp")
ax.semilogx(dates, [-shortfall(p) for p in costly], "o-", color=AQUA, label="mean loss in the worst 5 %")
reference_line(ax, dates, theory, "theory for the risk")
ax.set_ylim(0, 4.9)
ax.set_xticks([3, 13, 63, 252, 1008], ["3", "13", "63\n(daily)", "252", "1008"])
ax.minorticks_off()
ax.set_title("Risk against cost")
ax.set_xlabel("hedging dates over 3 months")
ax.legend(loc="upper right", fontsize=8.5)

ax = axes[2]
realized = np.arange(0.10, 0.3001, 0.02)
results = [simulate(63, realized=v, cost=0.0) for v in realized]
expected = [PREMIUM - float(op.price(**CONTRACT, vol=v)) for v in realized]
low, high = zip(*(np.quantile(p, [0.05, 0.95]) for p in results))
ax.fill_between(realized * 100, low, high, color=BLUE, alpha=0.12, linewidth=0, label="90 % of the paths")
ax.plot(realized * 100, [p.mean() for p in results], "o-", color=BLUE, label="mean P&L")
reference_line(ax, realized * 100, expected, "price(20 %) - price(realized)")
ax.axhline(0, color=MUTED, linewidth=0.8)
ax.set_title("Sold at 20 %, hedged daily")
ax.set_xlabel("realized volatility (%)")
ax.set_xticks(range(10, 31, 5))
ax.legend(loc="lower left", fontsize=8.5)
save(fig, "hedging")

rows = [(n, f"{f.std():.3f}", f"{t:.3f}", f"{cost:.3f}", f"{-shortfall(c):.3f}")
        for n, f, t, cost, c in zip(dates, free, theory, costs, costly)]
table("hedging", ("hedging dates", "std, no cost", "theory", "mean cost, 5 bp",
                  "mean loss in the worst 5 %, 5 bp"), rows)

rows = []
for realized_vol in (0.15, 0.20, 0.25):
    for hedge, name in ((SOLD_AT, "implied, 20 %"), (realized_vol, "realized")):
        if realized_vol == SOLD_AT and name == "realized":
            continue
        pnl = simulate(252, realized=realized_vol, hedge=hedge)
        difference = PREMIUM - float(op.price(**CONTRACT, vol=realized_vol))
        rows.append((f"{realized_vol:.0%}", name, f"{difference:+.3f}", f"{pnl.mean():+.3f}", f"{pnl.std():.3f}"))
table("wrong_volatility", ("realized volatility", "delta computed with", "price difference", "mean P&L",
                           "std"), rows)
