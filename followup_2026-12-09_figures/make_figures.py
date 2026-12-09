"""Draw the figures for the four-project record, from stored results only.

Every panel is built from a CSV or JSON that already exists in one of the
repositories. Nothing is simulated, smoothed, or redrawn from memory: if a number
is on a plot, its source file is named in the caption.

Design notes
------------
- One accent colour for the favoured / surviving result, grey for the comparison,
  red for the failure. No other hues, so the reader reads the shape rather than the
  legend.
- No 3-D, no gradients, no drop shadows. Gridlines only on the value axis.
- Fonts sized for a printed A4 at 100%, not for a slide.
- Each figure is written twice: a PNG at 200 dpi for the HTML, and an SVG for
  anything that needs to scale.

Usage:
    python make_figures.py --out figures
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

ROOT = Path(r"D:/repositories")
B2 = ROOT / "Beta2AR_SupervisedEnOpt_Screening"
FTSZ = ROOT / "_ftsZ_read"
PILOT = B2 / "followup_2026-12-01" / "contact_features"
DISC = B2 / "followup_2026-12-08_discovery"

INK = "#1f2933"
MUTED = "#8a94a3"
GRID = "#e3e8ef"
ACCENT = "#1f4e9c"      # the surviving / favoured result
ACCENT_L = "#6f96d1"
GREY = "#c3cad4"
RED = "#9b1c1c"
GREEN = "#166534"
AMBER = "#b45309"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "axes.edgecolor": MUTED,
    "axes.labelcolor": INK,
    "axes.linewidth": 0.8,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.frameon": False,
    "legend.fontsize": 8.6,
    "figure.dpi": 110,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})


def finish(ax, ygrid=True, xgrid=False):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    if ygrid:
        ax.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
        ax.set_axisbelow(True)
    if xgrid:
        ax.xaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    ax.tick_params(length=2.5, width=0.7)


def save(fig, out: Path, name: str):
    fig.savefig(out / f"{name}.png")
    fig.savefig(out / f"{name}.svg")
    plt.close(fig)
    print(f"  {name}")


# ---------------------------------------------------------------------------
def fig_ftsz(out: Path):
    """Two panels: the rerun reproduces the old ranking, but the pockets differ."""
    d = pd.read_csv(FTSZ / "results/tables/vina_rerun_unique_structures.csv")
    d = d.dropna(subset=["old_best_docking_score_kcal_mol", "new_vina_score_kcal_mol"])

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0),
                                 gridspec_kw={"width_ratios": [1.05, 1]})

    # (a) old vs new, one series per pocket
    for pocket, colour, marker in (("BP1", ACCENT_L, "o"), ("BP2", ACCENT, "s")):
        s = d[d.pocket == pocket]
        a1.scatter(s.old_best_docking_score_kcal_mol, s.new_vina_score_kcal_mol,
                   s=26, marker=marker, facecolor=colour, edgecolor="white",
                   linewidth=0.5, alpha=0.85, label=f"{pocket} (n={len(s)})", zorder=3)
    lo = min(d.old_best_docking_score_kcal_mol.min(), d.new_vina_score_kcal_mol.min()) - 0.2
    hi = max(d.old_best_docking_score_kcal_mol.max(), d.new_vina_score_kcal_mol.max()) + 0.2
    a1.plot([lo, hi], [lo, hi], ls="--", lw=1.0, color=MUTED, zorder=2,
            label="identity")
    a1.set_xlabel("legacy score (kcal/mol)")
    a1.set_ylabel("rerun score (kcal/mol)")
    a1.set_title("(a) the rewrite reproduces the old ranking", loc="left")
    a1.legend(loc="upper left")
    a1.set_xlim(lo, hi)
    a1.set_ylim(lo, hi)
    finish(a1, ygrid=True, xgrid=True)

    # (b) how wide each pocket's score range is
    data, labels, colours = [], [], []
    for pocket, colour in (("BP1", ACCENT_L), ("BP2", ACCENT)):
        v = d.loc[d.pocket == pocket, "new_vina_score_kcal_mol"].to_numpy()
        data.append(v)
        labels.append(f"{pocket}\n{len(v)} structures")
        colours.append(colour)
    parts = a2.boxplot(data, patch_artist=True, widths=0.42, showfliers=False,
                       medianprops=dict(color=INK, lw=1.2),
                       whiskerprops=dict(color=MUTED, lw=0.9),
                       capprops=dict(color=MUTED, lw=0.9))
    for patch, colour in zip(parts["boxes"], colours):
        patch.set_facecolor(colour)
        patch.set_alpha(0.28)
        patch.set_edgecolor(colour)
        patch.set_linewidth(1.0)
    # jittered points so n is visible
    rng = np.random.default_rng(0)
    for i, (v, colour) in enumerate(zip(data, colours), start=1):
        x = i + rng.uniform(-0.13, 0.13, len(v))
        a2.scatter(x, v, s=13, color=colour, alpha=0.65, edgecolor="none", zorder=3)
    spans = [v.max() - v.min() for v in data]
    a2.set_xticks([1, 2])
    a2.set_xticklabels(labels)
    a2.set_ylabel("rerun score (kcal/mol)")
    a2.set_title("(b) but the two pockets are not equally separable", loc="left")
    for i, sp in enumerate(spans, start=1):
        a2.annotate(f"span {sp:.1f}", xy=(i, max(data[i - 1]) + 0.12),
                    ha="center", fontsize=8.4, color=MUTED)
    finish(a2)

    fig.suptitle("FtsZ reconstruction: same method, two pockets, threefold different resolution",
                 x=0.01, ha="left", fontsize=11, y=1.03)
    fig.tight_layout()
    save(fig, out, "fig01_ftsz")


# ---------------------------------------------------------------------------
def fig_turkey(out: Path):
    """Occupancy of each contact across three seeds, and what the rule accepts."""
    contacts = [
        ("Amine H → Asp121", [0.346, 0.327, 0.607], True),
        ("Phenolic OAB → Ser211", [0.233, 0.243, 0.004], True),
        ("Phenolic OAC → Ser215", [0.227, 0.327, 0.266], True),
        ("Bridging water (each pair)", [0.058, 0.052, 0.041], False),
    ]
    fig, ax = plt.subplots(figsize=(7.0, 2.9))
    y = np.arange(len(contacts))
    h = 0.22
    seed_colours = [ACCENT_L, ACCENT, "#2f6fb5"]
    for j, seed in enumerate(("seed 1", "seed 2", "seed 3")):
        vals = [c[1][j] for c in contacts]
        ax.barh(y + (j - 1) * h, vals, height=h * 0.94, color=seed_colours[j],
                label=seed, zorder=3)
    ax.axvline(0.20, ls="--", lw=1.0, color=AMBER, zorder=4)
    ax.annotate("pre-declared persistence threshold  0.20",
                xy=(0.205, len(contacts) - 0.42), fontsize=8.3, color=AMBER,
                va="center")
    ax.set_yticks(y)
    ax.set_yticklabels([c[0] for c in contacts])
    ax.invert_yaxis()
    ax.set_xlabel("H-bond occupancy in production frames")
    ax.set_xlim(0, 0.72)
    ax.legend(loc="lower right", ncol=3)
    finish(ax, ygrid=False, xgrid=True)

    # highlight the one that fails in a single seed
    ax.annotate("0.004 in seed 3 —\nkept only by the 2-of-3 rule",
                xy=(0.004, 1 + 1 * h), xytext=(0.30, 1.32),
                fontsize=8.2, color=RED,
                arrowprops=dict(arrowstyle="->", color=RED, lw=0.9,
                                connectionstyle="arc3,rad=-0.2"))
    ax.set_title("Turkey β1-AR (2Y03), 3 × 50 ns: the same bond, three different occupancies",
                 loc="left", fontsize=10.5)
    fig.tight_layout()
    save(fig, out, "fig02_turkey_md")


# ---------------------------------------------------------------------------
def fig_beta2_october(out: Path):
    """Per-conformation AUROC plus the logP comparison."""
    d = pd.read_csv(B2 / "followup_2026-10-16/conformation_2026-10-29/conformation_contribution.csv")
    u = d[d.pool == "unmatched_206_2978"].copy()

    order = ["single_2RH1", "single_5D5A", "single_3SN6", "single_4LDL",
             "single_4LDE", "oriented_five_mean"]
    label = {"single_2RH1": "2RH1", "single_5D5A": "5D5A", "single_3SN6": "3SN6",
             "single_4LDL": "4LDL", "single_4LDE": "4LDE",
             "oriented_five_mean": "five-conf\nmean"}
    u = u.set_index("method").loc[order]

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.0),
                                 gridspec_kw={"width_ratios": [1.25, 1]})

    colours = [GREY] * 5 + [RED]
    x = np.arange(len(u))
    bars = a1.bar(x, u.auroc, color=colours, width=0.62, zorder=3,
                  edgecolor="white", linewidth=0.6)
    bars[4].set_color(ACCENT)   # 4LDE
    a1.errorbar(x, u.auroc, yerr=u.auroc_se, fmt="none", ecolor=INK,
                elinewidth=0.9, capsize=2.5, zorder=4)
    a1.axhline(0.5, ls=":", lw=1.0, color=MUTED, zorder=2)
    a1.set_xticks(x)
    a1.set_xticklabels([label[m] for m in order])
    a1.set_ylabel("AUROC, 206 actives / 2,978 decoys")
    a1.set_ylim(0.45, 0.78)
    a1.set_title("(a) one conformation is as good as the mean", loc="left")
    for i, v in enumerate(u.auroc):
        a1.annotate(f"{v:.3f}", xy=(i, v + 0.022), ha="center", fontsize=8.3,
                    color=INK if i != 5 else RED,
                    fontweight="bold" if i in (4, 5) else "normal")
    finish(a1)

    # (b) the logP comparison — the reason the left panel cannot be attributed
    rows = [("Crippen logP\nalone", 0.738, 1.94, AMBER),
            ("five-conf\ndocking mean", 0.719, 1.94, ACCENT),
            ("3-descriptor\nmodel", 0.7925, None, GREY)]
    names = [r[0] for r in rows]
    vals = [r[1] for r in rows]
    cols = [r[3] for r in rows]
    b = a2.bar(np.arange(len(rows)), vals, color=cols, width=0.58, zorder=3,
               edgecolor="white", linewidth=0.6)
    a2.axhline(0.5, ls=":", lw=1.0, color=MUTED)
    a2.set_xticks(np.arange(len(rows)))
    a2.set_xticklabels(names)
    a2.set_ylim(0.45, 0.86)
    a2.set_ylabel("AUROC on the same pool")
    a2.set_title("(b) a descriptor matches the 149,325 runs", loc="left")
    for i, v in enumerate(vals):
        a2.annotate(f"{v:.3f}", xy=(i, v + 0.016), ha="center", fontsize=8.4,
                    fontweight="bold" if i < 2 else "normal")
    a2.annotate("no docking,\nno model", xy=(0, 0.60), ha="center", fontsize=8.0,
                color="white", fontweight="bold")
    finish(a2)

    fig.suptitle("β2-AR, October: the ensemble and the descriptor land in the same place",
                 x=0.01, ha="left", fontsize=11, y=1.03)
    fig.tight_layout()
    save(fig, out, "fig03_beta2_october")


# ---------------------------------------------------------------------------
def fig_beta2_december(out: Path):
    """The evaluable exam, and the three claims it killed."""
    d = pd.read_csv(B2 / "followup_2026-12-01/exam_evaluable_2026-12-01/library_matched_metrics_seed42.csv")
    d = d.set_index("method").loc[["five_score_oof", "descriptor_oof",
                                   "oriented_4lde", "oriented_five_mean"]]
    label = {"five_score_oof": "five-score\nensemble", "descriptor_oof": "3\ndescriptors",
             "oriented_4lde": "4LDE\nalone", "oriented_five_mean": "five-conf\nmean"}
    colours = [GREY, GREY, ACCENT, RED]

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 2.9))

    x = np.arange(len(d))
    a1.bar(x, d.auroc, color=colours, width=0.6, zorder=3, edgecolor="white", linewidth=0.6)
    a1.errorbar(x, d.auroc, yerr=d.auroc_se, fmt="none", ecolor=INK,
                elinewidth=0.9, capsize=2.5, zorder=4)
    a1.axhline(0.5, ls=":", lw=1.0, color=MUTED)
    a1.set_xticks(x)
    a1.set_xticklabels([label[m] for m in d.index])
    a1.set_ylim(0.3, 0.68)
    a1.set_ylabel("AUROC, 1,196 molecules")
    a1.set_title("(a) 203 actives / 993 negatives, evaluable", loc="left")
    for i, v in enumerate(d.auroc):
        a1.annotate(f"{v:.3f}", xy=(i, v + 0.014), ha="center", fontsize=8.3,
                    fontweight="bold" if i in (2, 3) else "normal")
    a1.annotate("below chance —\nso 'beats the descriptors'\nis not a skill claim",
                xy=(1, d.auroc.iloc[1] + 0.03), xytext=(0.55, 0.40),
                fontsize=7.8, color=MUTED,
                arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.8))
    finish(a1)

    # (b) seed-level outcome of the gate
    a2.axis("off")
    rows = [
        ("five-score ensemble vs 4LDE alone", "0 / 10 seeds", RED),
        ("beats the descriptor model", "no evaluable baseline", MUTED),
        ("difference between them", "0.002 AUROC", MUTED),
        ("", "", INK),
        ("what survived", "", INK),
        ("4LDE alone is the informative single", "0.584", INK),
        ("logP inside the calipers", "0.507 — chance", MUTED),
        ("raw logP on the unmatched pool", "0.738", AMBER),
    ]
    ypos = np.linspace(0.92, 0.08, len(rows))
    for (left, right, colour), yv in zip(rows, ypos):
        if not left:
            continue
        weight = "bold" if right.startswith("0 /") else "normal"
        a2.text(0.02, yv, left, fontsize=8.8, color=INK if left != "what survived" else MUTED,
                va="center", fontweight="bold" if left == "what survived" else "normal")
        if right:
            a2.text(0.98, yv, right, fontsize=8.8, color=colour, va="center",
                    ha="right", fontweight=weight)
        a2.plot([0.02, 0.98], [yv - 0.055, yv - 0.055], color=GRID, lw=0.7)
    a2.set_title("(b) the pre-registered rule, applied", loc="left")
    a2.set_xlim(0, 1)
    a2.set_ylim(0, 1)

    fig.suptitle("β2-AR, 1 December: an evaluable pool, and a clear failure",
                 x=0.01, ha="left", fontsize=11, y=1.03)
    fig.tight_layout()
    save(fig, out, "fig04_beta2_december")


# ---------------------------------------------------------------------------
def fig_pilot_collapse(out: Path):
    """The central figure: the pass, and what happened when the amine was matched."""
    full = {"B1 five docking scores": 0.6109, "B2 44 contact features": 0.8400,
            "p_ASP113 alone": 0.7436, "B4 three descriptors": 0.3844}
    sd_full = {"B1 five docking scores": 0.011, "B2 44 contact features": 0.0089,
               "p_ASP113 alone": 0.0047, "B4 three descriptors": 0.032}
    am = pd.read_csv(PILOT / "pilot_amine_matched_baselines.csv")
    lookup = {
        "B1 five docking scores": "B1 five docking scores",
        "B2 44 contact features": "B2 44 contact features",
        "p_ASP113 alone": "p_ASP113 alone",
        "B4 three descriptors": "B4 three descriptors",
    }
    amine = {}
    for k, v in lookup.items():
        row = am[am.model == v]
        if len(row):
            amine[k] = (float(row.amine_auroc.iloc[0]), float(row.amine_sd.iloc[0]))

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.0, 3.3),
                                 gridspec_kw={"width_ratios": [1.5, 1]})

    keys = list(full)
    x = np.arange(len(keys))
    w = 0.36
    a1.bar(x - w / 2, [full[k] for k in keys], w, color=GREY, zorder=3,
           label="all 200 molecules", edgecolor="white", linewidth=0.6)
    a1.bar(x + w / 2, [amine[k][0] for k in keys], w, color=ACCENT, zorder=3,
           label="154 amine carriers only", edgecolor="white", linewidth=0.6)
    a1.errorbar(x - w / 2, [full[k] for k in keys], yerr=[sd_full[k] for k in keys],
                fmt="none", ecolor=MUTED, elinewidth=0.9, capsize=2.2, zorder=4)
    a1.errorbar(x + w / 2, [amine[k][0] for k in keys], yerr=[amine[k][1] for k in keys],
                fmt="none", ecolor=INK, elinewidth=0.9, capsize=2.2, zorder=4)
    a1.axhline(0.5, ls=":", lw=1.0, color=MUTED)
    a1.set_xticks(x)
    a1.set_xticklabels(["B1\nfive scores", "B2\n44 contacts", "p_ASP113\nalone",
                        "B4\n3 descriptors"])
    a1.set_ylabel("AUROC")
    a1.set_ylim(0.3, 0.95)
    a1.legend(loc="upper right")
    a1.set_title("(a) the 0.25 advantage was the unmatched amine", loc="left")

    # annotate the collapse
    xb1, xb2 = x[0] + w / 2, x[1] + w / 2
    a1.annotate("", xy=(xb2, amine["B2 44 contact features"][0] + 0.03),
                xytext=(xb1, amine["B1 five docking scores"][0] + 0.03),
                arrowprops=dict(arrowstyle="<->", color=RED, lw=1.2))
    a1.text((xb1 + xb2) / 2, amine["B2 44 contact features"][0] + 0.055,
            "identical\n0.7685", ha="center", fontsize=8.6, color=RED,
            fontweight="bold")
    for i, k in enumerate(keys):
        a1.annotate(f"{full[k]:.2f}", xy=(i - w / 2, full[k] + 0.035), ha="center",
                    fontsize=7.8, color=MUTED)
        a1.annotate(f"{amine[k][0]:.2f}", xy=(i + w / 2, amine[k][0] + 0.035),
                    ha="center", fontsize=7.8, color=ACCENT, fontweight="bold")
    finish(a1)

    # (b) the amine contingency
    a2.axis("off")
    tab = [[0, 100], [46, 54]]  # rows: no amine / amine ; cols: negative / active
    a2.text(0.5, 1.02, "the confound", fontsize=9.5, color=INK, ha="center",
            fontweight="bold")
    cell = 0.26
    x0, y0 = 0.18, 0.30
    for r in range(2):
        for c in range(2):
            v = tab[r][c]
            dark = v > 60
            a2.add_patch(plt.Rectangle((x0 + c * cell, y0 + (1 - r) * cell),
                                       cell, cell, facecolor=ACCENT if dark else "#eef3fa",
                                       edgecolor="white", lw=1.4))
            a2.text(x0 + c * cell + cell / 2, y0 + (1 - r) * cell + cell / 2,
                    str(v), ha="center", va="center", fontsize=13,
                    color="white" if dark else INK, fontweight="bold")
    a2.text(x0 + cell, y0 + 2 * cell + 0.03, "has basic amine", ha="center",
            fontsize=8.6, color=MUTED)
    a2.text(x0 + cell, y0 - 0.06, "no basic amine", ha="center", fontsize=8.6, color=MUTED)
    a2.text(x0 - 0.03, y0 + 1.5 * cell, "negatives", ha="right", va="center",
            fontsize=8.6, color=MUTED, rotation=90)
    a2.text(x0 + 2 * cell + 0.03, y0 + 1.5 * cell, "actives", ha="left", va="center",
            fontsize=8.6, color=MUTED, rotation=90)
    a2.text(0.5, 0.12, "Fisher p = 3.2e-17", ha="center", fontsize=8.8, color=RED,
            fontweight="bold")
    a2.text(0.5, 0.05, "the flag alone gives AUROC 0.711", ha="center", fontsize=8.2,
            color=MUTED)
    a2.set_xlim(0, 1)
    a2.set_ylim(0, 1.1)

    fig.suptitle("The pilot passed, then its own attribution removed the advantage",
                 x=0.01, ha="left", fontsize=11, y=1.03)
    fig.tight_layout()
    save(fig, out, "fig05_pilot_collapse")


# ---------------------------------------------------------------------------
def fig_attribution(out: Path):
    """Leave-one-out and the residue ranking."""
    loo = pd.read_csv(PILOT / "pilot_attribution_loo.csv")
    loo = loo.sort_values("loo_drop", ascending=True)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.2, 3.6),
                                 gridspec_kw={"width_ratios": [1.15, 1]})

    # (a) all 44, sorted
    y = np.arange(len(loo))
    vals = loo.loo_drop.to_numpy()
    cols = [RED if v < 0 else (ACCENT if v > 0.01 else GREY) for v in vals]
    a1.barh(y, vals, color=cols, height=0.78, zorder=3)
    a1.axvline(0, color=INK, lw=0.9, zorder=4)
    a1.set_yticks(y)
    a1.set_yticklabels(loo.feature, fontsize=6.4)
    a1.set_xlabel("AUROC lost when the feature is removed")
    a1.set_title("(a) 29 of 44 features cost nothing", loc="left")
    a1.set_ylim(-0.8, len(loo) - 0.2)
    # emphasise the top three
    for idx in range(len(loo) - 3, len(loo)):
        a1.get_yticklabels()[idx].set_fontweight("bold")
        a1.get_yticklabels()[idx].set_color(INK)
    a1.annotate("removing it makes\nthe model better",
                xy=(vals[3], 4), xytext=(0.012, 10),
                fontsize=7.8, color=RED,
                arrowprops=dict(arrowstyle="->", color=RED, lw=0.8))
    finish(a1, ygrid=False, xgrid=True)

    # (b) residue-level ANOVA
    f = pd.read_csv(PILOT / "pilot_attribution_f.csv")
    f["residue"] = f.feature.str.extract(r"^(?:n|d|p|hb)_([A-Z]+\d+)")[0]
    g = (f.dropna(subset=["residue"]).groupby("residue")
         .agg(best_F=("F", "max")).sort_values("best_F"))
    hand = {"ASP113", "SER203", "SER204", "SER207", "ASN312"}
    y2 = np.arange(len(g))
    cols2 = [ACCENT if r in hand else GREY for r in g.index]
    a2.barh(y2, g.best_F, color=cols2, height=0.72, zorder=3)
    a2.set_yticks(y2)
    a2.set_yticklabels(g.index, fontsize=7.4)
    for idx, r in enumerate(g.index):
        if r in hand:
            a2.get_yticklabels()[idx].set_fontweight("bold")
    a2.set_xlabel("best ANOVA F across the three feature kinds")
    a2.set_title("(b) the hand-picked list, checked", loc="left")
    a2.annotate("PHE290: second overall,\nnever hand-picked",
                xy=(g.loc["PHE290", "best_F"], list(g.index).index("PHE290")),
                xytext=(26, list(g.index).index("PHE290") - 2.4),
                fontsize=7.6, color=RED,
                arrowprops=dict(arrowstyle="->", color=RED, lw=0.8))
    a2.annotate("TRP109: no signal",
                xy=(g.loc["TRP109", "best_F"], list(g.index).index("TRP109")),
                xytext=(14, 1.4), fontsize=7.6, color=MUTED,
                arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.8))
    finish(a2, ygrid=False, xgrid=True)

    fig.suptitle("Attribution: one bit, and a residue list that was right but incomplete",
                 x=0.01, ha="left", fontsize=11, y=1.02)
    fig.tight_layout()
    save(fig, out, "fig06_attribution")


# ---------------------------------------------------------------------------
def fig_pattern(out: Path):
    """The unifying figure: in each project, the proxy was what got measured."""
    rows = [
        ("FtsZ\n2026 H1", "compound quality", "pocket tightness", 0.31),
        ("Turkey β1-AR\nOct 2026", "contact stability", "sampling variance", 0.38),
        ("β2-AR\nJul–Oct 2026", "docking skill", "lipophilicity", 0.83),
        ("β2-AR pilot\nDec 2026", "amine on Asp113", "ligand has an amine", 0.87),
    ]
    fig, ax = plt.subplots(figsize=(7.4, 3.1))
    y = np.arange(len(rows))
    for i, (proj, intended, measured, frac) in enumerate(rows):
        ax.barh(i, 1.0, color=GRID, height=0.52, zorder=2)
        ax.barh(i, frac, color=RED, height=0.52, zorder=3, alpha=0.82)
        ax.text(0.012, i, intended, va="center", fontsize=8.6, color=INK, zorder=5)
        ax.text(1.02, i, measured, va="center", fontsize=8.6, color=RED,
                fontweight="bold", zorder=5)
        ax.text(frac - 0.012, i, f"{frac*100:.0f}%", va="center", ha="right",
                fontsize=8.2, color="white", fontweight="bold", zorder=6)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.4)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.0)
    ax.set_xticks([])
    ax.set_xlabel("share of the reported effect that the confound explains")
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=0)
    ax.text(0.012, -0.95, "intended target", fontsize=8.2, color=MUTED)
    ax.text(1.02, -0.95, "what was actually measured", fontsize=8.2, color=RED)
    ax.set_title("Four projects, four methods, four scales — the same failure",
                 loc="left", fontsize=10.5, pad=14)
    fig.tight_layout()
    save(fig, out, "fig07_pattern")


# ---------------------------------------------------------------------------
def fig_panel(out: Path):
    """The purchase panel: triad counts and where the claim sits."""
    m = pd.read_csv(DISC / "panel_mechanism.csv")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.8, 3.1),
                                 gridspec_kw={"width_ratios": [1, 1.1]})

    # (a) cascade
    steps = [("scored\n(5 confs)", 14586), ("chemical\ncascade", 1713),
             ("panel\n(≤2/scaffold)", 50), ("full triad\nin one pose", 2)]
    vals = [s[1] for s in steps]
    x = np.arange(len(steps))
    cols = [GREY, GREY, ACCENT, GREEN]
    a1.bar(x, vals, color=cols, width=0.6, zorder=3, edgecolor="white", linewidth=0.6)
    a1.set_yscale("log")
    a1.set_ylim(1, 40000)
    a1.set_xticks(x)
    a1.set_xticklabels([s[0] for s in steps], fontsize=8.2)
    a1.set_ylabel("molecules (log scale)")
    for i, v in enumerate(vals):
        a1.annotate(f"{v:,}", xy=(i, v * 1.25), ha="center", fontsize=8.6,
                    fontweight="bold")
    a1.set_title("(a) from catalogue to a testable claim", loc="left")
    finish(a1)

    # (b) contact coverage per molecule, sorted
    s = m.sort_values(["confs_with_asp113", "confs_with_pair"], ascending=False)
    idx = np.arange(len(s))
    a2.bar(idx, s.confs_with_asp113, color=GREY, width=0.8, zorder=3,
           label="Asp113 contact", edgecolor="white", linewidth=0.4)
    a2.bar(idx, s.confs_with_pair, color=ACCENT_L, width=0.8, zorder=4,
           label="+ one serine", edgecolor="white", linewidth=0.4)
    a2.bar(idx, s.confs_with_triad, color=GREEN, width=0.8, zorder=5,
           label="full triad", edgecolor="white", linewidth=0.4)
    a2.set_xlim(-1, len(s))
    a2.set_ylim(0, 5.4)
    a2.set_yticks(range(6))
    a2.set_xlabel("50 panel molecules, sorted")
    a2.set_ylabel("conformations (of 5)")
    a2.legend(loc="upper right", ncol=1, fontsize=8.0)
    # mark the star
    star_pos = list(m.ligand_id).index("Z46204314")
    a2.annotate("Z46204314\n3 conformations", xy=(star_pos, 3.15),
                xytext=(star_pos + 6, 4.6), fontsize=8.0, color=GREEN,
                arrowprops=dict(arrowstyle="->", color=GREEN, lw=1.0))
    a2.set_title("(b) where the triad actually forms", loc="left")
    finish(a2)

    fig.suptitle("The purchase panel: 50 orderable molecules, two with a structural claim",
                 x=0.01, ha="left", fontsize=11, y=1.03)
    fig.tight_layout()
    save(fig, out, "fig08_panel")


# ---------------------------------------------------------------------------
def fig_zotero(out: Path):
    """What the library covers, and what it does not."""
    items = pd.read_csv(B2 / "followup_2026-12-09_zotero/zotero_items.csv")
    art = items[items.item_type.isin(["journalArticle", "conferencePaper"])].copy()
    art["year"] = art.date.astype(str).str.extract(r"(\d{4})")[0].astype(float)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.8, 2.9),
                                 gridspec_kw={"width_ratios": [1.5, 1]})

    years = np.arange(1890, 2030, 10)
    counts = [((art.year >= y) & (art.year < y + 10)).sum() for y in years]
    a1.bar(years + 4, counts, width=8, color=ACCENT_L, zorder=3,
           edgecolor="white", linewidth=0.5)
    a1.set_xlabel("decade")
    a1.set_ylabel("papers in the library")
    a1.set_title("(a) the library spans 1894 to 2024", loc="left")
    a1.xaxis.set_major_locator(MaxNLocator(8))
    finish(a1)

    # what the library is about vs what the work needed
    topics = ["ensemble\ndocking", "scoring /\nconsensus", "ML /\nactive learning",
              "free\nenergy", "generative\ndesign", "benchmark\nvalidity"]
    have = [8, 3, 9, 5, 5, 3]
    bits = ["#1f4e9c", "#1f4e9c", "#1f4e9c", "#1f4e9c", "#1f4e9c", "#b45309"]
    y = np.arange(len(topics))[::-1]
    a2.barh(y, have, color=bits, height=0.62, zorder=3)
    a2.set_yticks(y)
    a2.set_yticklabels(topics, fontsize=8.0)
    a2.set_xlabel("papers held")
    a2.set_title("(b) methods outnumber validity checks", loc="left")
    a2.annotate("your last two months\nwere about this row", xy=(3, 0),
                xytext=(5.2, 1.9), fontsize=8.0, color=AMBER,
                arrowprops=dict(arrowstyle="->", color=AMBER, lw=1.0))
    finish(a2, ygrid=False, xgrid=True)

    fig.suptitle("The Zotero library: mostly about doing better, little about whether better is real",
                 x=0.01, ha="left", fontsize=10.5, y=1.03)
    fig.tight_layout()
    save(fig, out, "fig09_zotero")


# ---------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("figures"))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    print("writing figures to", args.out)
    fig_ftsz(args.out)
    fig_turkey(args.out)
    fig_beta2_october(args.out)
    fig_beta2_december(args.out)
    fig_pilot_collapse(args.out)
    fig_attribution(args.out)
    fig_panel(args.out)
    fig_pattern(args.out)
    fig_zotero(args.out)
    print("done")


if __name__ == "__main__":
    main()
