"""Shared by the studies: chart style and tables."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "figure.dpi": 160, "savefig.facecolor": "white", "font.size": 9.5,
    "text.color": INK, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.edgecolor": GRID, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 10.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7, "axes.axisbelow": True,
    "lines.linewidth": 2, "lines.markersize": 6, "lines.markeredgecolor": "white",
    "legend.frameon": False, "xtick.minor.visible": False, "ytick.minor.visible": False,
})


def reference_line(ax, x, y, label):
    ax.plot(x, y, color=MUTED, linewidth=1.5, dashes=(4, 2.7), marker="", label=label, zorder=1)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / f"{name}.png")
    plt.close(fig)


def table(name, header, rows):
    """Prints a Markdown table and stores it in results/."""
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(cell) for cell in row) + " |" for row in rows]
    text = "\n".join(lines) + "\n"
    (ROOT / "results" / f"{name}.md").write_text(text)
    print(f"\n{name}\n{text}")
