#!/usr/bin/env python3
"""183-mm FigS5: Strain2bScan versus StrainScan on three curated reference sets."""
import csv
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter, ScalarFormatter

rows = list(csv.DictReader(open("results/species_expansion.tsv"), delimiter="\t"))
labels = []
for row in rows:
    label = row["species"].replace("_", " ").replace("Mycobacterium", "M.").replace("Akkermansia", "A.").replace("Prevotella", "P.")
    if "DNF" in row["ss_profile_s"]:
        label += "\nStrainScan DNF"
    labels.append(label)

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 7,
    "axes.titlesize": 6.5, "axes.labelsize": 7, "xtick.labelsize": 6,
    "ytick.labelsize": 6.5, "legend.fontsize": 5.5, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": .65, "legend.frameon": False,
})
x = np.arange(len(rows)); width = .18
fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.15), layout="constrained")

ax = axes[0]
s2b_p = [float(row["s2b_precision"]) for row in rows]
s2b_r = [float(row["s2b_recall"]) for row in rows]
ss_p = [float(row["ss_precision"]) if row["ss_precision"] != "DNF" else np.nan for row in rows]
ss_r = [float(row["ss_recall"]) if row["ss_recall"] != "DNF" else np.nan for row in rows]
bars = [
    ax.bar(x - 1.5*width/2, s2b_p, width/2, label="2bScan precision", color="#4C78A8"),
    ax.bar(x - .5*width/2, s2b_r, width/2, label="2bScan recall", color="#A0CBE8"),
    ax.bar(x + .5*width/2, ss_p, width/2, label="StrainScan precision", color="#636363"),
    ax.bar(x + 1.5*width/2, ss_r, width/2, label="StrainScan recall", color="#BDBDBD"),
]
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_ylabel("Accuracy"); ax.set_ylim(0, 1.12)
ax.set_title("A Precision and recall", loc="left", fontweight="bold")
ax.legend(loc="upper center", bbox_to_anchor=(.5,-.38), ncols=2, columnspacing=.6, handlelength=.9)

ax = axes[1]
s2b_t = [float(row["s2b_profile_s"]) for row in rows]
ss_t = [float(row["ss_profile_s"]) if "DNF" not in row["ss_profile_s"] else np.nan for row in rows]
ax.bar(x-width/2, s2b_t, width, label="Strain2bScan", color="#4C78A8")
ax.bar(x+width/2, ss_t, width, label="StrainScan", color="#636363")
ax.set_yscale("log"); ax.set_xticks(x); ax.set_xticklabels(labels)
ax.yaxis.set_minor_formatter(NullFormatter())
yform = ScalarFormatter(); yform.set_scientific(False); ax.yaxis.set_major_formatter(yform)
ax.set_ylabel("Profile time (s, log)"); ax.set_ylim(top=max(max(s2b_t), max(v for v in ss_t if not np.isnan(v)))*20)
ax.set_title("B Profiling time", loc="left", fontweight="bold")

ax = axes[2]
s2b_m = [float(row["s2b_rss_mb"]) for row in rows]
ss_m = [float(row["ss_rss_mb"]) if "DNF" not in row["ss_rss_mb"] else np.nan for row in rows]
ax.bar(x-width/2, s2b_m, width, label="Strain2bScan", color="#4C78A8")
ax.bar(x+width/2, ss_m, width, label="StrainScan", color="#636363")
ax.set_yscale("log"); ax.set_xticks(x); ax.set_xticklabels(labels)
ax.yaxis.set_minor_formatter(NullFormatter())
yform = ScalarFormatter(); yform.set_scientific(False); ax.yaxis.set_major_formatter(yform)
ax.set_ylabel("Peak RSS (MB, log)"); ax.set_ylim(top=max(max(s2b_m), max(v for v in ss_m if not np.isnan(v)))*20)
ax.set_title("C Peak memory", loc="left", fontweight="bold")

fig.savefig("figures/source_panels/species_expansion.png", dpi=600)
fig.savefig("figures/source_panels/species_expansion.pdf")
fig.savefig("figures/source_panels/species_expansion.svg")
print("wrote 183-mm species-expansion figure")
