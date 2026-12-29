#!/usr/bin/env python3
"""Figure 2: genome-distance preservation summary and all-species rank-rank panels."""
import os
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PAPER=os.path.expanduser("~/Downloads/Strain2bScan-paper")
PD=Path(PAPER)/"results/pairdist"
TSV=f"{PAPER}/results/mash_2brad_vs_16s_recomputed.tsv"
OUT=f"{PAPER}/figures/source_panels/mash_2brad_vs_16s"

rows=[line.rstrip("\n").split("\t") for line in open(TSV)
      if line.strip() and not line.startswith("#") and not line.startswith("species")]
stat={row[0]:{"n":int(row[1]),"rho2":float(row[3]),"lo2":float(row[4]),"hi2":float(row[5]),
              "rho16":float(row[6]),"lo16":float(row[7]),"hi16":float(row[8])} for row in rows}

def rankpct(values):
    values=np.asarray(values,float); n=len(values)
    order=np.argsort(values,kind="mergesort"); ranks=np.empty(n)
    i=0
    while i<n:
        j=i
        while j+1<n and values[order[j+1]]==values[order[i]]: j+=1
        ranks[order[i:j+1]]=(i+j)/2.0
        i=j+1
    return ranks/(n-1) if n>1 else ranks*0

def short_species(species):
    genus,species_epithet=species.split("_",1)
    return genus[0]+". "+species_epithet.replace("_"," ")

def genus_species(species):
    genus,species_epithet=species.split("_",1)
    return genus+" "+species_epithet.replace("_"," ")

plt.rcParams.update({
    "font.family":"Arial","font.size":18,"axes.titlesize":17.0,"axes.labelsize":17.0,
    "xtick.labelsize":15.0,"ytick.labelsize":16.0,"legend.fontsize":15.0,
    "axes.linewidth":1.0,"pdf.fonttype":42,"ps.fonttype":42,
    "figure.dpi":250,"savefig.dpi":250,"savefig.bbox":"tight",
})

fig=plt.figure(figsize=(16.5,15.5))
gs=fig.add_gridspec(2,1,height_ratios=[.72,1.05],hspace=.20,
                    left=.165,right=.88,top=.945,bottom=.045)

# Panel A: quantitative summary for all 15 panels. Paired dots with bootstrap CIs
# preserve the measured interval without encoding a point estimate as bar area.
ax=fig.add_subplot(gs[0])
data=sorted(stat.items(),key=lambda item:item[1]["rho2"]-item[1]["rho16"])
y=np.arange(len(data)); offset=.17
rho2=np.array([item[1]["rho2"] for item in data])
lo2=np.array([item[1]["lo2"] for item in data]); hi2=np.array([item[1]["hi2"] for item in data])
rho16=np.array([item[1]["rho16"] for item in data])
lo16=np.array([item[1]["lo16"] for item in data]); hi16=np.array([item[1]["hi16"] for item in data])
# Pair-connecting guides make the two-marker contrast easy to read without
# implying interpolation between methods.
for yi,a,b in zip(y,rho2,rho16):
    ax.plot([a,b],[yi-offset,yi+offset],color=".82",linewidth=1.1,zorder=1)
ax.errorbar(rho2,y+offset,xerr=np.vstack([rho2-lo2,hi2-rho2]),fmt="o",
            markersize=8.5,color="#1F77B4",markeredgecolor="white",markeredgewidth=.8,
            elinewidth=1.5,capsize=3.5,capthick=1.5,ecolor="#0B3D66",zorder=4)
ax.errorbar(rho16,y-offset,xerr=np.vstack([rho16-lo16,hi16-rho16]),fmt="o",
            markersize=8.5,color="#D62728",markeredgecolor="white",markeredgewidth=.8,
            elinewidth=1.5,capsize=3.5,capthick=1.5,ecolor="#7A1416",zorder=4)
ax.set_yticks(y); ax.set_yticklabels([genus_species(species) for species,_ in data],style="italic")
ax.set_xlabel("Spearman ρ between strain and whole-genome distance")
ax.set_xlim(-.35,1.10); ax.set_ylim(-.72,len(data)-.28); ax.axvline(0,color=".55",linewidth=.9)
median2=np.median(rho2); median16=np.median(rho16)
ax.axvline(median2,color="#1F77B4",ls="--",linewidth=1.6)
ax.axvline(median16,color="#D62728",ls="--",linewidth=1.6)
fig.text(.885,.665,f"2bRAD median = {median2:.2f}\n16S median = {median16:.2f}",
         ha="left",va="top",fontsize=15,
         bbox=dict(boxstyle="round,pad=.36",facecolor="white",edgecolor=".75"))
ax.grid(alpha=.22,axis="x")
fig.text(.028,.952,"A",fontsize=23,fontweight="bold",ha="left",va="bottom")

# Panel B: every species, ordered from lowest to highest 16S concordance.
files=sorted(PD/f"{species}.tsv" for species in stat)
files=[path for path in files if path.exists()]
if len(files)!=15:
    raise ValueError(f"expected 15 pair-distance tables, found {len(files)}")
order=sorted(files,key=lambda path:stat[path.stem]["rho16"])
inner=gs[1].subgridspec(3,5,wspace=.22,hspace=.48)
for k,path in enumerate(order):
    species=path.stem; values=stat[species]
    ax=fig.add_subplot(inner[k//5,k%5])
    pairs=[line.rstrip("\n").split("\t") for line in open(path)][1:]
    wgs=rankpct([float(row[2]) for row in pairs])
    b2=rankpct([float(row[3]) for row in pairs])
    s16=rankpct([float(row[4]) for row in pairs])
    # 16S distances are highly tied. Draw each tied rank as a horizontal band so
    # the compression inherent in a 15-panel composite cannot hide the bands.
    for band in np.unique(s16):
        ax.hlines(band,-.04,1.04,color="#D62728",alpha=.11,linewidth=3.0,zorder=1)
    ax.scatter(wgs,b2,s=14,color="#1F77B4",alpha=.38,edgecolors="none",label="2bRAD",zorder=3)
    ax.scatter(wgs,s16,s=11,color="#D62728",alpha=.34,edgecolors="none",label="16S rRNA",zorder=3)
    ax.plot([0,1],[0,1],color=".45",ls="--",linewidth=1.1,zorder=4)
    genus,species_epithet=species.split("_",1)
    title_species=f"$\\it{{{genus[0]}.\\ {species_epithet.replace('_',' ')}}}$"
    ax.set_title(f"{title_species}\nρ {values['rho2']:.2f} / {values['rho16']:.2f}  (n={len(pairs)})",
                 fontsize=16.5,pad=8)
    ax.set_xlim(-.04,1.04); ax.set_ylim(-.04,1.04)
    ax.set_xticks([0,.5,1]); ax.set_yticks([0,.5,1])
    ax.tick_params(labelsize=14.5); ax.grid(alpha=.18)
    if k==0: ax.set_ylabel("Marker-distance rank",fontsize=16)
fig.text(.028,.492,"B",fontsize=23,fontweight="bold",ha="left",va="bottom")
# One color key serves both the paired-dot summary (A) and rank-rank panels (B).
from matplotlib.lines import Line2D
shared_handles=[Line2D([0],[0],marker="o",linestyle="",color="#1F77B4",markersize=9,
                       markeredgecolor="white",markeredgewidth=.8,label="2bRAD"),
                Line2D([0],[0],marker="o",linestyle="",color="#D62728",markersize=9,
                       markeredgecolor="white",markeredgewidth=.8,label="16S rRNA")]
fig.legend(shared_handles,[h.get_label() for h in shared_handles],
           loc="upper right",bbox_to_anchor=(.985,.975),ncol=2,frameon=True,framealpha=.96,
           handletextpad=.25,columnspacing=.8,borderaxespad=.15,fontsize=17)
fig.supxlabel("Whole-genome-distance rank",x=.575,y=.004,fontsize=17)

fig.savefig(f"{OUT}.png",bbox_inches="tight",facecolor="white")
fig.savefig(f"{OUT}.pdf",bbox_inches="tight",facecolor="white")
print(f"2bRAD median {median2:.3f}; 16S median {median16:.3f}; Panel B includes all {len(order)} species")
