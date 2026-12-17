"""Figures for the journal revision. Draw directly from the released summaries."""
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.ticker import PercentFormatter

INK, MUTE, TEAL, ORANGE, GRID = "#152f42", "#4d6675", "#006e75", "#ba470d", "#d9e3e7"


def score_chart(results):
    data = pd.read_csv(results / "revision/scores/strata.tsv", sep="\t")
    data = data[(data.policy == "primary") & data.endpoint.isin(["raw", "fraction"])]
    index = ["platform", "dataset", "section_id", "size"]
    pairs = data.pivot(index=index, columns=["endpoint", "generator"], values="rate")
    count = data[(data.generator == "transplant") & (data.endpoint == "raw")].set_index(index)
    if pairs.isna().any().any() or not pairs.index.equals(count.sort_index().index):
        raise ValueError("Unmatched cells in the geometry comparison")
    fig = Figure(figsize=(8, 5.2))
    names = {"D2": "MERFISH", "D4": "Slide-tags", "S1": "Lung", "S2": "Breast"}
    sizes = sorted(set(pairs.index.get_level_values("size")))
    cohorts = pairs.index.droplevel("size").unique()
    ypos = np.arange(len(cohorts), dtype=float)[::-1]
    ypos += np.array([.32 * sum(cohorts[i][0] != cohorts[i+1][0]
                              for i in range(j, len(cohorts)-1)) for j in range(len(cohorts))])
    axes = fig.subplots(1, len(sizes), sharey=True)
    fig.subplots_adjust(left=.235, right=.985, bottom=.14, top=.80, wspace=.23)
    limit = np.ceil(pairs.max().max() * 5 + .01)/5
    fig.text(.012, .94, "Rejection by tissue section", fontsize=13, weight="bold", color=INK)
    for i, (ax, n) in enumerate(zip(axes, sizes)):
        ax.set_title(f"{n} cells", fontsize=11, loc="left", color=INK, fontweight="bold", pad=10)
        ax.set_xlim(-.025, limit + .126)
        ax.set_ylim(-.6, ypos[0] + .6)
        ax.set_xticks(np.arange(0, limit+.001, .2))
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.set_yticks(ypos, [f"{names[d]}  {s.replace('_Puck1','')}" for _, d, s in cohorts])
        ax.tick_params(length=0, labelcolor=INK, labelsize=9, pad=5)
        ax.spines[:].set_visible(False)
        ax.grid(axis="x", color=GRID, lw=.7)
        ax.set_axisbelow(True)
        ax.text(limit+.105, 1.035, "Placed", transform=ax.get_xaxis_transform(),
                ha="right", fontsize=8.5, color=MUTE)
        ax.axvline(.05, color=MUTE, lw=.9, ls="--", zorder=1)
        for key, y in zip(cohorts, ypos):
            k = (*key, n)
            m = int(count.loc[k, "masks"]) if k in count.index else 0
            ax.text(limit+.105, y, str(m), ha="right", va="center", color=MUTE, fontsize=9)
            if not m:
                ax.text(.12, y, "No placements", ha="left", va="center",
                        color=MUTE, size=8.5, style="italic")
                continue
            row = pairs.loc[k]
            for variable, delta, color, shape, label in [
                    ("raw", .13, ORANGE, "o", "Marker sum"),
                    ("fraction", -.13, TEAL, "s", "Fraction of cell total")]:
                x = [row[variable, "scattered"], row[variable, "transplant"]]
                ax.plot(x, [y+delta]*2, color=color, lw=1.15)
                for j, a in enumerate(x):
                    ax.plot(a, y+delta, marker=shape, mfc="white" if not j else color,
                            mec=color, ms=5.1, mew=1.05, zorder=3,
                            label=label if j and not i and y == ypos[0] else None)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0, .935),
               ncol=2, labelcolor=INK, frameon=False, handletextpad=.2, columnspacing=.9, fontsize=9.4)
    fig.text(.515, .884, "Open   scattered      Filled   transferred", color=INK, fontsize=9.4)
    fig.text(.605, .025, "Share of tests rejecting at nominal 5%", ha="center", fontsize=9.5, color=INK)
    return fig


def run(root):
    results = root / "results"
    out = results / "revision/figures"
    out.mkdir(exist_ok=True)
    for name, draw in [("sections", score_chart)]:
        fig = draw(results)
        fig.savefig(out / f"{name}.png", dpi=360, facecolor="white")
        fig.savefig(out / f"{name}.pdf", metadata={"CreationDate": None, "Author": None})
        fig.clear()


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[2])
