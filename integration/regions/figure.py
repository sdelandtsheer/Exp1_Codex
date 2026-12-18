"""Reproduce the annotated region, label-split and equal-budget panels."""
from __future__ import annotations

import os
from pathlib import Path

for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).parent / "data/mpl"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from .d6 import ROOT, OUT, SAMPLES, load_section

KP = "#006c80"
TARGET = "#bb4b27"
INK = "#26333b"
GRID = "#d6dee1"
GOLD = "#c78a25"
LABELS = {"section_rank": ("Spot ranks", TARGET), "region_welch": ("Region means", KP)}


def key(color, label, style="-", symbol=None):
    return Line2D([], [], lw=1.6, marker=symbol, ms=5, color=color, label=label, ls=style)


def maps(fig, root):
    fig.text(.035, .97, "A    Perturb-map lung sections", weight="bold", size=10)
    colors = [KP, TARGET, "#bdcbd0"]
    labels = ["Generic KP", "Tgfbr2", "Other annotated spots"]
    fig.legend(handles=[key(c, s, "none", "o") for c, s in zip(colors, labels)], ncol=3,
               loc="upper right", bbox_to_anchor=(.985, .998), columnspacing=.7, handletextpad=.1)
    for j, (section, (_, name)) in enumerate(SAMPLES.items()):
        obs = load_section(root, section)[0]
        ax = fig.add_axes([.026 + .24*j, .675, .228, .24])
        category = np.select([obs.region.str.startswith(k, na=False).to_numpy(dtype=bool)
                              for k in ("KP_", "Tgfbr2")], [0, 1], default=2)
        for i in [2, 0, 1]:
            xy = obs.loc[category == i]
            ax.scatter(xy.x_um, xy.y_um, color=colors[i], s=3.0, linewidths=0)
        for columns, fn in [(obs.x_um, ax.set_xlim), (obs.y_um, ax.set_ylim)]:
            mid = (columns.max() + columns.min()) / 2
            fn(mid - 3450, mid + 3450)
        ax.invert_yaxis()
        ax.set_aspect("equal")
        ax.set_axis_off()
        if j == 0:
            ax.plot([.01, .01+1000/6900], [.02, .02], transform=ax.transAxes,
                    color=INK, lw=1.5, clip_on=False)
            ax.text(.01, .052, "1 mm", transform=ax.transAxes, size=7)
        ax.set_title(f"{section.replace('_', ' ')}  ·  mouse {name.split('.')[0]}", size=8, pad=2)


def split_panels(fig, splits):
    splits = splits.loc[splits.family.eq("all")]
    for j in [0, 1]:
        ax = fig.add_axes([.104 + .49*j, .385, .36, .228])
        label = "B    Nominal rejections" if not j else "C    BH discoveries"
        ax.set_title(label, weight="bold", loc="left", size=10, pad=7)
        for method, (_, c) in LABELS.items():
            for kind, ls in [("annotated", "-"), ("shuffle", "--")]:
                part = splits[(splits.method == method) & (splits.layout == kind)]
                v = np.sort(part.discoveries if j else part.rate)
                edge = 5000 if j else .62
                ax.step(np.r_[0, v, edge], np.r_[np.arange(len(v)+1)/len(v), 1.],
                        where="post", c=c, ls=ls, lw=1.5)
        ax.set_ylim(-.014, 1.02)
        ax.set_yticks([0., .25, .5, .75, 1])
        ax.yaxis.set_major_formatter(PercentFormatter(1., decimals=0))
        ax.grid(axis="y", color=GRID, lw=.5)
        ax.set_axisbelow(True)
        if j:
            ax.set_xscale("symlog", linthresh=1)
            ax.set_xlim(-.07, 5000)
            ax.set_xticks([0, 1, 10, 100, 1000], ["0", "1", "10", "100", "1,000"])
            ax.set_xlabel("Genes called per assignment")
        else:
            ax.axvline(.05, color=INK, lw=.75, ls=":", zorder=-1)
            ax.set_xlim(0, .62)
            ax.xaxis.set_major_formatter(PercentFormatter(1., decimals=0))
            ax.set_ylabel("Cumulative assignments")
            ax.set_xlabel("Genes with P < 0.05")
    handles = [key(color, label) for label, color in LABELS.values()]
    handles += [key(INK, "Annotated"), key(INK, "Shuffled within section", "--")]
    fig.legend(handles=handles, ncol=4, loc="center", bbox_to_anchor=(.52, .297),
               columnspacing=1.1, handletextpad=.5)


def budget_panels(fig, pairs):
    fig.text(.035, .24, "D    Fixed observations per arm", weight="bold", size=10)
    handles = [key(c, s, "none", m) for c, s, m in
               [(KP, "20 groups", "o"), (GOLD, "5 groups", "D")]]
    fig.legend(handles=handles, ncol=2, loc="center right", bbox_to_anchor=(.966, .245),
               columnspacing=1, handletextpad=.2)
    sel = pairs.loc[pairs.unit.eq("clone") & pairs.paired_sections.gt(0)]
    for j, e in enumerate([0., .2, .4]):
        ax = fig.add_axes([.249 + .247*j, .061, .212, .128])
        data = sel[sel.effect.eq(e)].sort_values(["platform", "budget"])
        ax.set_title(["No spike", "+20%", "+40%"][j], size=8, pad=3)
        y = np.arange(len(data))
        ax.hlines(y, data.few_rate, data.many_rate, color=GRID, lw=2)
        ax.scatter(data.few_rate, y, marker="D", s=20, c=GOLD, edgecolors="white", lw=.4, zorder=3)
        ax.scatter(data.many_rate, y, s=22, c=KP, edgecolors="white", lw=.4, zorder=4)
        ax.set_ylim(len(data)-.5, -.5)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, lw=.5)
        if not j:
            ax.axvline(.05, color=INK, lw=.75, ls=":")
        ax.set_xlim(0, [.065, .25, .5][j])
        ax.set_xticks([[0, .02, .04, .06], [0, .1, .2], [0, .2, .4]][j])
        ax.xaxis.set_major_formatter(PercentFormatter(1., decimals=0))
        labels = [f"{r.platform.capitalize()}  ·  {r.budget:,} ({r.paired_sections})"
                  for r in data.itertuples()]
        ax.set_yticks(y, labels if j == 0 else [])
    fig.text(.61, .004, "Nominal rejection rate, group-level Welch test", ha="center")


def run(root=ROOT):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "legend.frameon": False,
                         "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": .65, "xtick.color": INK, "ytick.color": INK,
                         "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": INK})
    fig = plt.figure(figsize=(7.4, 7.4))
    out = root / OUT
    maps(fig, root)
    split_panels(fig, pd.read_parquet(out / "all_splits.parquet"))
    budget_panels(fig, pd.read_csv(out / "r3_budget.tsv", sep="\t"))
    path = out.parent / "regions"
    fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None}, bbox_inches="tight")
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    run()
