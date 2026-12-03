#!/usr/bin/env python3
"""Figure 9: benchmark validity of the validation pools.

Three panels, three claims.

(a) On the main validation pool, single descriptors with no model and no
    docking score. Crippen logP is drawn separately because it is the point.
(b) In a caliper-matched window, every signal collapses and logP falls to
    chance. Same colours, different ordering.
(c) In the pool that is large enough to carry the pre-registered rule, one
    conformation matches the learned ensemble and the five-conformation mean is
    worse than either.

Reads the json files written by single_property_full_pool.py,
reconcile_with_september.py, run_exam_v2.py and single_signal_baselines.py.
Writes fig9_benchmark_validity.{png,svg}.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent
SCREEN = OUT / "fig9_benchmark_validity.png"

INK = "#1f2933"
MUTED = "#7b8794"
ACCENT = "#b45309"     # the descriptor / property signal
DOCK = "#1f6f8b"       # docking signal
ENSEMBLE = "#6b4e71"   # learned
CHANCE = "#c9d1d9"


def style(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(MUTED)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(colors=INK, labelsize=8)
    ax.grid(axis="x", color=CHANCE, linewidth=0.7)
    ax.set_axisbelow(True)


def panel_a(ax):
    data = json.load(open(OUT / "single_property_full_pool.json", encoding="utf-8"))
    rows = data["signals"]
    rows = [r for r in rows]
    rows.sort(key=lambda r: r["auroc"])
    labels, values, colors = [], [], []
    for r in rows:
        name = r["signal"]
        if name == "docking_mean(5 conf)":
            name, colour = "docking mean (5 conformations)", DOCK
        elif name == "logp":
            name, colour = "Crippen logP", ACCENT
        else:
            name = {
                "hbd": "H-bond donors",
                "hba": "H-bond acceptors",
                "rotb": "rotatable bonds",
                "hac": "heavy atoms",
                "mw": "molecular weight",
                "tpsa": "TPSA",
            }.get(name, name)
            colour = MUTED
        labels.append(name)
        values.append(r["auroc"])
        colors.append(colour)
    y = np.arange(len(labels))
    ax.barh(y, values, color=colors, height=0.62)
    ax.axvline(0.5, color=INK, linewidth=1.0, linestyle=(0, (4, 3)))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlim(0, 0.85)
    ax.set_xlabel("AUROC on the 206 / 2,978 validation pool", fontsize=8, color=INK)
    for yi, value in zip(y, values):
        ax.text(value + 0.012, yi, f"{value:.3f}", va="center", fontsize=7.5,
                color=INK if value > 0.5 else MUTED)
    ax.set_title("a   A single descriptor matches the docking ensemble",
                 loc="left", fontsize=9.5, color=INK, pad=8)
    style(ax)


def panel_b(ax):
    data = json.load(open(OUT / "reconciliation.json", encoding="utf-8"))
    full = next(r for r in data if r["scenario"].startswith("S1"))
    cal = next(r for r in data if r["scenario"].startswith("S4"))
    singles = json.load(open(OUT / "single_signal_baselines.json", encoding="utf-8"))
    logp_cal = next((s["auroc"] for s in singles["dude_property_matched"]["signals_ranked_by_abs_deviation"]
                     if s["signal"] == "logp"), float("nan"))

    groups = [
        ("5-score ensemble", "five_score", ENSEMBLE),
        ("5-conformation mean", "oriented_mean", DOCK),
        ("4LDE alone", "oriented_4lde", DOCK),
        ("logP alone", None, ACCENT),
    ]
    x = np.arange(len(groups))
    width = 0.36
    unmatched = [full["five_score"], full["oriented_mean"], full["oriented_4lde"],
                 next(s["auroc"] for s in json.load(
                     open(OUT / "single_property_full_pool.json", encoding="utf-8"))["signals"]
                      if s["signal"] == "logp")]
    matched = [cal["five_score"], cal["oriented_mean"], cal["oriented_4lde"], logp_cal]
    ax.bar(x - width / 2, unmatched, width, color=[g[2] for g in groups],
           alpha=0.42, label="whole pool (206 / 2,978)")
    ax.bar(x + width / 2, matched, width, color=[g[2] for g in groups],
           label="caliper-matched (141 / 561)")
    ax.axhline(0.5, color=INK, linewidth=1.0, linestyle=(0, (4, 3)))
    ax.set_xticks(x)
    ax.set_xticklabels([g[0] for g in groups], fontsize=7.5, rotation=18, ha="right")
    ax.set_ylim(0.4, 0.85)
    ax.set_ylabel("AUROC", fontsize=8, color=INK)
    for xi, value in zip(x - width / 2, unmatched):
        ax.text(xi, value + 0.008, f"{value:.2f}", ha="center", fontsize=7, color=MUTED)
    for xi, value in zip(x + width / 2, matched):
        ax.text(xi, value + 0.008, f"{value:.2f}", ha="center", fontsize=7, color=INK)
    ax.legend(fontsize=7, frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, -0.30), ncol=2, handlelength=1.1)
    ax.set_title("b   Matching on properties removes the gradient",
                 loc="left", fontsize=9.5, color=INK, pad=8)
    style(ax)


def panel_c(ax):
    d = json.load(open(OUT / "exam_decision_v2.json", encoding="utf-8"))
    pool = d["library_property_matched"]
    summary = pool["seed_summary"]
    order = [
        ("4LDE alone", "oriented_4lde", DOCK),
        ("5-score ensemble", "five_score_oof", ENSEMBLE),
        ("5-conformation mean", "oriented_five_mean", DOCK),
        ("descriptor model", "descriptor_oof", ACCENT),
    ]
    labels = [o[0] for o in order]
    means = [summary[f"{o[1]}__auroc"]["mean"] for o in order]
    sds = [summary[f"{o[1]}__auroc"]["sd"] for o in order]
    boot = pool["secondary_scaffold_bootstrap"]
    keymap = {"oriented_4lde": "oriented_4lde", "five_score_oof": "five_score_oof_seed42",
              "oriented_five_mean": "oriented_five_mean", "descriptor_oof": "descriptor_oof_seed42"}
    lo = []
    hi = []
    for o in order:
        b = boot.get(keymap[o[1]]) or {}
        if b.get("n_valid"):
            lo.append(means[order.index(o)] - b["auroc_boot_ci95_lo"])
            hi.append(b["auroc_boot_ci95_hi"] - means[order.index(o)])
        else:
            lo.append(0.0)
            hi.append(0.0)

    x = np.arange(len(labels))
    ax.bar(x, means, 0.55, color=[o[2] for o in order])
    ax.errorbar(x, means, yerr=[lo, hi], fmt="none", ecolor=INK, elinewidth=1.0,
                capsize=3, capthick=1.0)
    ax.axhline(0.5, color=INK, linewidth=1.0, linestyle=(0, (4, 3)))
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.5, rotation=18, ha="right")
    ax.set_ylim(0.34, 0.70)
    ax.set_ylabel("AUROC", fontsize=8, color=INK)
    for xi, value, up in zip(x, means, hi):
        ax.text(xi, value + max(up, 0.0) + 0.012, f"{value:.3f}", ha="center",
                fontsize=7.5, color=INK)
    ax.set_title("c   Where the rule could be evaluated, one structure is enough",
                 loc="left", fontsize=9.5, color=INK, pad=8)
    ax.text(0.02, 0.03, "bars: mean of 10 seeds\nwhiskers: 95% scaffold bootstrap",
            transform=ax.transAxes, ha="left", fontsize=6.8, color=MUTED)
    style(ax)


def main() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.7),
                             gridspec_kw={"width_ratios": [1.55, 1.0, 1.0]})
    panel_a(axes[0])
    panel_b(axes[1])
    panel_c(axes[2])
    fig.tight_layout(w_pad=2.6)
    fig.savefig(OUT / "fig9_benchmark_validity.png", dpi=400, bbox_inches="tight")
    fig.savefig(OUT / "fig9_benchmark_validity.svg", bbox_inches="tight")
    print(f"wrote {OUT / 'fig9_benchmark_validity.png'}")
    print(f"wrote {OUT / 'fig9_benchmark_validity.svg'}")


if __name__ == "__main__":
    main()
