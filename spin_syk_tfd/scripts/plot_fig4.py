"""Draw Fig. 4 of arXiv:2605.03017 in the paper's style, with error bars.

Usage (from the repository root):
    python3 scripts/plot_fig4.py                     # reads data/fig4_summary.csv
    python3 scripts/plot_fig4.py path/to/fig4_summary.csv

Writes figures/fig4.pdf and figures/fig4.png.

Points are means over disorder realizations; error bars are standard errors
(std / sqrt(n)). As in the submitted figure, the curves are cubic splines in
log c (monotone, PCHIP) through all computed couplings, and the axes show c = 0.0207 ... 1.129.
Needs numpy, scipy and matplotlib; uses LaTeX for text when it is installed.
"""
import csv
import os
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter
from scipy.interpolate import PchipInterpolator

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "data", "fig4_summary.csv")
rows = list(csv.DictReader(open(path)))
N = int(rows[0]["N"])

COLORS = {2: "#6b94c7", 4: "#cc786e", 6: "#78ab78"}   # sampled from the submitted figure
XLIM = (0.0198, 1.30)

usetex = shutil.which("latex") is not None
plt.rcParams.update({
    "text.usetex": usetex,
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman"],
    "mathtext.fontset": "cm",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 10,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "axes.linewidth": 0.85,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 3.5, "ytick.major.size": 3.5,
    "xtick.minor.size": 2.0, "ytick.minor.size": 2.0,
    "xtick.major.width": 0.9, "ytick.major.width": 0.9,
    "xtick.minor.width": 0.7, "ytick.minor.width": 0.7,
})


def series(q, key):
    rs = sorted((r for r in rows if int(r["q"]) == q), key=lambda r: float(r["c"]))
    c = np.array([float(r["c"]) for r in rs])
    m = np.array([float(r[f"{key}_mean"]) for r in rs])
    e = np.array([float(r[f"{key}_se"]) for r in rs])
    shown = np.array([r["in_fig4"] == "1" for r in rs])
    return c, m, e, shown


def smooth(c, y, log_y):
    """Monotone cubic (PCHIP) in log c, and log y on the log panel, through the computed points."""
    ok = (c <= 3.4) & (y > 0 if log_y else True)
    xs = np.log10(c[ok])
    ys = np.log10(y[ok]) if log_y else y[ok]
    spl = PchipInterpolator(xs, ys)
    xf = np.linspace(np.log10(XLIM[0]), np.log10(XLIM[1]), 400)
    yf = spl(xf)
    return 10 ** xf, (10 ** yf if log_y else yf)


def style(ax):
    ax.set_xscale("log")
    ax.set_xlim(*XLIM)
    ax.grid(True, which="major", color="0.82", lw=0.7)
    ax.grid(True, which="minor", color="0.86", lw=0.5, ls=(0, (1, 2)))
    ax.set_axisbelow(True)
    ax.set_xlabel(r"$c$")


fig, (ax_b, ax_f) = plt.subplots(2, 1, figsize=(3.8, 3.45))
fig.subplots_adjust(left=0.165, right=0.975, top=0.93, bottom=0.095, hspace=0.36)

for q in (2, 4, 6):
    col = COLORS[q]
    for ax, key, log_y in ((ax_b, "beta_star", True), (ax_f, "F", False)):
        c, m, e, shown = series(q, key)
        xs, ys = smooth(c, m, log_y)
        ax.plot(xs, ys, color=col, lw=1.5, zorder=2, solid_capstyle="round")
        ax.errorbar(c[shown], m[shown], yerr=e[shown], fmt="none", ecolor=col,
                    elinewidth=0.8, capsize=1.6, capthick=0.8, zorder=3)
        ax.plot(c[shown], m[shown], "o", ms=4.3, mfc="white", mec=col, mew=1.0, zorder=4,
                label=rf"$q = {q}$" if ax is ax_b else None)

style(ax_b)
ax_b.set_yscale("log")
ax_b.set_ylim(0.11, 45)
ax_b.yaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
ax_b.yaxis.set_minor_formatter(NullFormatter())
ax_b.set_ylabel(r"$\beta_\star$")
ax_b.set_title(rf"Spin SYK $(N = {N})$", pad=5)
leg = ax_b.legend(loc="lower left", frameon=True, fancybox=False, edgecolor="black", framealpha=1,
                  handletextpad=0.5, borderpad=0.4, labelspacing=0.25, markerscale=0.9)
leg.get_frame().set_linewidth(0.9)

style(ax_f)
ax_f.set_ylim(0.762, 1.008)
ax_f.yaxis.set_major_locator(FixedLocator([0.8, 0.85, 0.9, 0.95, 1.0]))
ax_f.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
ax_f.set_ylabel(r"$\mathcal{F}$")

for ax, lab in ((ax_b, "(a)"), (ax_f, "(b)")):
    y_top = ax.get_position().y1
    fig.text(0.015, y_top, r"\textbf{" + lab + "}" if usetex else lab,
             ha="left", va="top", fontsize=9.5, fontweight="bold")

out = os.path.join(ROOT, "figures")
os.makedirs(out, exist_ok=True)
fig.savefig(os.path.join(out, "fig4.pdf"))
fig.savefig(os.path.join(out, "fig4.png"), dpi=300)
print("Wrote figures/fig4.pdf and figures/fig4.png")
