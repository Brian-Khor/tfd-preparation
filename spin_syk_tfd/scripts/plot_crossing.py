"""Fidelity against coupling c and against beta_star, to show why the q curves cross.

Usage (from the repository root):
    python3 scripts/plot_crossing.py                 # reads data/fig4_summary.csv

Writes figures/F_vs_c_and_beta.pdf and .png, in the style of Fig. 4.

(a) F vs c, as in Fig. 4(b): the q curves cross.
(b) The same points against their own beta_star: comparing at equal temperature
    instead of equal c removes most of the crossing.
Points are means over disorder realizations with standard-error bars (on both
axes in (b)). Curves are the Fig. 4 interpolations: PCHIP in log c for F(c) and
log beta_star(c), drawn parametrically in (b).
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

COLORS = {2: "#6b94c7", 4: "#cc786e", 6: "#78ab78"}
CLIM = (0.0198, 1.30)

usetex = shutil.which("latex") is not None
plt.rcParams.update({
    "text.usetex": usetex, "font.family": "serif", "font.serif": ["Computer Modern Roman"],
    "mathtext.fontset": "cm", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 10,
    "legend.fontsize": 7.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.linewidth": 0.85, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 3.5, "ytick.major.size": 3.5, "xtick.minor.size": 2.0, "ytick.minor.size": 2.0,
    "xtick.major.width": 0.9, "ytick.major.width": 0.9, "xtick.minor.width": 0.7, "ytick.minor.width": 0.7,
})


def series(q):
    rs = sorted((r for r in rows if int(r["q"]) == q), key=lambda r: float(r["c"]))
    get = lambda k: np.array([float(r[k]) for r in rs])
    shown = np.array([r["in_fig4"] == "1" for r in rs])
    return get("c"), get("F_mean"), get("F_se"), get("beta_star_mean"), get("beta_star_se"), shown


def interp(c, y, log_y):
    ok = (c <= 3.4) & ((y > 0) if log_y else True)
    f = PchipInterpolator(np.log10(c[ok]), np.log10(y[ok]) if log_y else y[ok])
    return (lambda cc: 10 ** f(np.log10(cc))) if log_y else (lambda cc: f(np.log10(cc)))


def grid(ax):
    ax.grid(True, which="major", color="0.82", lw=0.7)
    ax.grid(True, which="minor", color="0.86", lw=0.5, ls=(0, (1, 2)))
    ax.set_axisbelow(True)


def f_axis(ax):
    ax.set_ylim(0.762, 1.008)
    ax.yaxis.set_major_locator(FixedLocator([0.8, 0.85, 0.9, 0.95, 1.0]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylabel(r"$\mathcal{F}$")


fig, (ax_c, ax_b) = plt.subplots(2, 1, figsize=(3.8, 3.45))
fig.subplots_adjust(left=0.165, right=0.975, top=0.93, bottom=0.095, hspace=0.36)

cf = np.logspace(np.log10(CLIM[0]), np.log10(CLIM[1]), 400)
for q in (2, 4, 6):
    col = COLORS[q]
    c, F, Fe, B, Be, shown = series(q)
    Ff, Bf = interp(c, F, False), interp(c, B, True)
    mk = dict(ms=4.3, mfc="white", mec=col, mew=1.0, zorder=4)
    eb = dict(fmt="none", ecolor=col, elinewidth=0.8, capsize=1.6, capthick=0.8, zorder=3)
    # (a) F vs c
    ax_c.plot(cf, Ff(cf), color=col, lw=1.5, zorder=2)
    ax_c.errorbar(c[shown], F[shown], yerr=Fe[shown], **eb)
    ax_c.plot(c[shown], F[shown], "o", label=rf"$q = {q}$", **mk)
    # (b) F vs beta_star, same points, same interpolation drawn parametrically in c
    ax_b.plot(Bf(cf), Ff(cf), color=col, lw=1.5, zorder=2)
    ax_b.errorbar(B[shown], F[shown], xerr=Be[shown], yerr=Fe[shown], **eb)
    ax_b.plot(B[shown], F[shown], "o", **mk)

ax_c.set_xscale("log"); ax_c.set_xlim(*CLIM); ax_c.set_xlabel(r"$c$")
f_axis(ax_c); grid(ax_c)
ax_c.set_title(rf"Spin SYK $(N = {N})$", pad=5)
leg = ax_c.legend(loc="lower left", frameon=True, fancybox=False, edgecolor="black", framealpha=1,
                  handletextpad=0.5, borderpad=0.4, labelspacing=0.25, markerscale=0.9)
leg.get_frame().set_linewidth(0.9)

ax_b.set_xscale("log"); ax_b.set_xlim(0.15, 50); ax_b.set_xlabel(r"$\beta_\star$")
ax_b.xaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
ax_b.xaxis.set_minor_formatter(NullFormatter())
f_axis(ax_b); grid(ax_b)

for ax, lab in ((ax_c, "(a)"), (ax_b, "(b)")):
    fig.text(0.015, ax.get_position().y1, r"\textbf{" + lab + "}" if usetex else lab,
             ha="left", va="top", fontsize=9.5, fontweight="bold")

out = os.path.join(ROOT, "figures")
os.makedirs(out, exist_ok=True)
fig.savefig(os.path.join(out, "F_vs_c_and_beta.pdf"))
fig.savefig(os.path.join(out, "F_vs_c_and_beta.png"), dpi=300)
print("Wrote figures/F_vs_c_and_beta.pdf and .png")
