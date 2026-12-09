"""Draw the publication trajectory for the Hansen main-line analysis."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

INK = "#1f2933"
MUTED = "#8a94a3"
GRID = "#e3e8ef"
ACCENT = "#1f4e9c"
ACCENT_L = "#6f96d1"
GREEN = "#166534"
AMBER = "#b45309"
PURPLE = "#5b21b6"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.edgecolor": MUTED,
    "axes.linewidth": 0.8,
    "legend.frameon": False,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})


def theme_of(row) -> str:
    """Assign one primary theme per paper, in a fixed priority order.

    Keyword-based, which is crude, so the caption says so. The point is the shape of
    the trajectory, not a precise bibliography; a mis-assigned paper moves one bar by
    one unit and does not change any reading below.
    """
    t = str(row["title"]).lower()
    if "glun3" in t or "glun1/3" in t or "nr3" in t:
        return "GluN3"
    if "triheteromer" in t or "isoform" in t or "subunit composition" in t:
        return "triheteromer"
    if "pharmacol rev" in t or "structure, function" in t or "methods mol biol" in t:
        return "review / methods"
    if "structural" in t or "crystal structure" in t or "structural basis" in t or "crystal" in t:
        return "structural basis"
    if "allosteric" in t or "potentiat" in t or "modulat" in t or "non-competitive" in t:
        return "allostery"
    if ("design" in t or "synthesis" in t or "structure-activity" in t
            or "analog" in t or "derivative" in t or "agonists" in t and "derivatives" in t):
        return "ligand chemistry"
    if "n-methyl-d-aspartate" in t or "nmda" in t or "glutamate receptor" in t:
        return "receptor pharmacology"
    return "early / peripheral"


def main(out: Path):
    d = pd.read_csv(Path(__file__).with_name("publications.csv"))
    d["theme"] = d.apply(theme_of, axis=1)

    order = ["ligand chemistry", "receptor pharmacology", "allostery",
             "structural basis", "triheteromer", "GluN3", "review / methods",
             "early / peripheral"]
    colours = {
        "ligand chemistry": "#c8d3e0",
        "receptor pharmacology": "#93a3b8",
        "allostery": ACCENT_L,
        "structural basis": ACCENT,
        "triheteromer": GREEN,
        "GluN3": PURPLE,
        "review / methods": AMBER,
        "early / peripheral": "#e8ecf1",
    }

    fig = plt.figure(figsize=(7.8, 4.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.7, 1], hspace=0.62)
    a1 = fig.add_subplot(gs[0])
    a2 = fig.add_subplot(gs[1])

    # ---- (a) stacked count per year
    years = np.arange(2003, 2027)
    bottom = np.zeros(len(years))
    for th in order:
        counts = np.array([((d.year == y) & (d.theme == th)).sum() for y in years])
        if counts.sum() == 0:
            continue
        a1.bar(years, counts, bottom=bottom, color=colours[th], width=0.78,
               label=th, edgecolor="white", linewidth=0.5, zorder=3)
        bottom += counts
    a1.set_xlabel("year")
    a1.set_ylabel("papers")
    a1.set_xlim(2002.4, 2026.6)
    a1.set_ylim(0, 9.5)
    a1.legend(loc="upper left", ncol=4, fontsize=7.6, handlelength=1.0,
              columnspacing=1.0, borderpad=0.2)
    a1.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    a1.set_axisbelow(True)
    for s in ("top", "right"):
        a1.spines[s].set_visible(False)
    a1.tick_params(length=2.5, width=0.7)
    a1.set_title("(a) 84 papers, coloured by primary theme", loc="left", fontsize=10.2)

    # phase annotations
    phases = [
        (2006, 2012, "binding-site mapping\n(Emory, Traynelis)"),
        (2013, 2019, "triheteromers +\nstructural basis"),
        (2020, 2026, "GluN3"),
    ]
    for x0, x1, label in phases:
        a1.annotate("", xy=(x1, 9.0), xytext=(x0, 9.0),
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=1.2))
        a1.text((x0 + x1) / 2, 9.15, label, ha="center", va="bottom",
                fontsize=7.2, color=MUTED, linespacing=1.3)

    # ---- (b) theme by 5-year block, as a matrix
    blocks = [2000, 2005, 2010, 2015, 2020, 2025]
    d["block"] = (d.year // 5) * 5
    rows = [t for t in order if t != "early / peripheral"]
    m = np.zeros((len(rows), len(blocks)))
    for i, th in enumerate(rows):
        for j, b in enumerate(blocks):
            m[i, j] = ((d.block == b) & (d.theme == th)).sum()
    vmax = m.max() if m.max() > 0 else 1
    for i, th in enumerate(rows):
        for j, b in enumerate(blocks):
            v = m[i, j]
            alpha = 0.12 + 0.88 * (v / vmax)
            a2.add_patch(Rectangle((j, i), 0.94, 0.9,
                                   facecolor=colours[th], alpha=alpha,
                                   edgecolor="white", lw=1.5))
            if v > 0:
                a2.text(j + 0.47, i + 0.45, int(v), ha="center", va="center",
                        fontsize=8.4, color=INK if alpha < 0.62 else "white",
                        fontweight="bold" if v == vmax else "normal")
    a2.set_xlim(0, len(blocks))
    a2.set_ylim(len(rows), 0)
    a2.set_xticks(np.arange(len(blocks)) + 0.47)
    a2.set_xticklabels([f"{b}–{b+4}" for b in blocks], fontsize=7.6)
    a2.set_yticks(np.arange(len(rows)) + 0.45)
    a2.set_yticklabels(rows, fontsize=7.8)
    for s in a2.spines.values():
        s.set_visible(False)
    a2.tick_params(length=0)
    a2.set_title("(b) the same data as a theme × period matrix", loc="left",
                 fontsize=10.2, pad=6)

    fig.suptitle("Kasper B. Hansen: 84 papers, 2003–2026, three phases",
                 x=0.01, ha="left", fontsize=11, y=1.01)
    fig.savefig(out / "fig11_hansen_trajectory.png")
    fig.savefig(out / "fig11_hansen_trajectory.svg")
    plt.close(fig)
    print("  fig11_hansen_trajectory")
    print()
    print(d.groupby("theme").size().sort_values(ascending=False).to_string())


if __name__ == "__main__":
    main(Path(r"D:/repositories/Beta2AR_SupervisedEnOpt_Screening/followup_2026-12-09_hansen"))
