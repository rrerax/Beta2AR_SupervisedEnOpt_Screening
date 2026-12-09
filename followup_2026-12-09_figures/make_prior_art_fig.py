"""Draw the prior-art map: which repository answers which of this project's problems."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

INK = "#1f2933"
MUTED = "#8a94a3"
GRID = "#e3e8ef"
ACCENT = "#1f4e9c"
ACCENT_L = "#6f96d1"
GREEN = "#166534"
AMBER = "#b45309"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})


def main(out: Path):
    repos = [
        "vina-rescore\n(CDK2, PLIF)",
        "InteractionOCSVM\n(GPCR, one-class)",
        "SCORCH2\n(ECIF+BINANA)",
        "Benchmark_VS\n(43 targets)",
        "MLValidation\n(bias control)",
    ]
    problems = [
        "pose\nvalidity",
        "scaffold\nsplit",
        "feature\nattribution",
        "bias /\nconfound",
        "cross-library\ntransfer",
        "cross-target\naggregation",
    ]
    # 0 = not addressed, 1 = addressed, 2 = addressed and this project used it
    m = np.array([
        [0, 1, 2, 2, 0, 0],   # vina-rescore
        [0, 0, 0, 0, 2, 0],   # InteractionOCSVM
        [0, 0, 1, 0, 0, 0],   # SCORCH2
        [2, 0, 0, 0, 0, 2],   # Benchmark_VS
        [0, 0, 1, 2, 0, 0],   # MLValidation
    ])

    fig, ax = plt.subplots(figsize=(7.6, 3.0))
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            v = m[i, j]
            colour = {0: "#f7f9fc", 1: ACCENT_L, 2: ACCENT}[v]
            ax.add_patch(plt.Rectangle((j, i), 0.94, 0.94, facecolor=colour,
                                       edgecolor="white", lw=2))
            if v == 2:
                ax.text(j + 0.47, i + 0.47, "✓", ha="center", va="center",
                        fontsize=13, color="white", fontweight="bold")
            elif v == 1:
                ax.text(j + 0.47, i + 0.47, "·", ha="center", va="center",
                        fontsize=16, color="white", fontweight="bold")

    ax.set_xlim(0, m.shape[1] * 1.0)
    ax.set_ylim(m.shape[0], 0)
    ax.set_xticks(np.arange(m.shape[1]) + 0.47)
    ax.set_xticklabels(problems, fontsize=7.8)
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(m.shape[0]) + 0.47)
    ax.set_yticklabels(repos, fontsize=7.8)
    for side in ax.spines.values():
        side.set_visible(False)
    ax.tick_params(length=0)

    ax.text(0, m.shape[0] + 1.05, "✓  used in this project", fontsize=8, color=ACCENT,
            fontweight="bold")
    ax.text(2.2, m.shape[0] + 1.05, "·  addressed upstream", fontsize=8, color=MUTED)
    ax.set_title("Which prior-art repository answers which problem",
                 loc="left", fontsize=10.5, pad=30)
    fig.tight_layout()
    fig.savefig(out / "fig10_prior_art.png")
    fig.savefig(out / "fig10_prior_art.svg")
    plt.close(fig)
    print("  fig10_prior_art")


if __name__ == "__main__":
    main(Path("figures"))
