#!/usr/bin/env python3
"""183-mm FigS6: inStrain requires a dereplicated reference (MSA-1002 shotgun)."""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/figS_instrain_derep"

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 7,
    "axes.titlesize": 7, "axes.labelsize": 7, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 6, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": .65, "legend.frameon": False,
})

groups = ["Non-dereplicated\n164-genome reference", "Dereplicated\n98%-ANI reference"]
values = np.array([[.29, 1.00, .46], [.97, .97, .99]])
metrics = ["Precision", "Recall", "F1"]
colors = ["#4C78A8", "#E15759", "#76B7B2"]

fig, ax = plt.subplots(figsize=(7.2, 3.0), layout="constrained")
x = np.arange(len(groups))
width = .22
for index, (metric, color) in enumerate(zip(metrics, colors)):
    bars = ax.bar(x + (index - 1) * width, values[:, index], width, color=color, label=metric)
    for bar, value in zip(bars, values[:, index]):
        ax.text(bar.get_x() + bar.get_width()/2, value + .015, f"{value:.2f}",
                ha="center", va="bottom", fontsize=6.5)
ax.set_xticks(x); ax.set_xticklabels(groups)
ax.set_ylabel("Score")
ax.set_ylim(0, 1.13)
ax.set_yticks([0, .25, .50, .75, 1.0])
ax.set_title("inStrain requires a dereplicated reference (MSA-1002 shotgun)", loc="left", fontweight="bold")
ax.legend(loc="upper center", ncols=3, columnspacing=.8, handlelength=.9)
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT.with_suffix(".png"), dpi=600)
fig.savefig(OUT.with_suffix(".pdf"))
fig.savefig(OUT.with_suffix(".svg"))
print("wrote 183-mm inStrain derep control")
