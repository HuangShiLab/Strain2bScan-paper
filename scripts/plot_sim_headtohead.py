#!/usr/bin/env python3
"""Fig 11 - systematic Strain2bScan vs StrainScan head-to-head on the 15-species simulated benchmark.
Six panels: (A-C) single-species precision/recall/F1 vs depth; (D) per-species DB build time;
(E) same-environment profile time vs depth; (F) multi-species profiling time per community sample.
Reads the reproducible StrainScan-rerun accuracy tables plus archived cost/timing tables;
writes figures/source_panels/sim_headtohead.{png,pdf}."""
import os, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np

S2B, SS, SG, ISN = "#1f77b4", "#8c8c8c", "#2ca02c", "#cc79a7"        # blue=Strain2bScan, grey=StrainScan, green=StrainGST, magenta=inStrain
DEPTHS = ["0.5", "1", "3", "5", "10"]

def load(p): return list(csv.DictReader(open(p), delimiter="\t"))

bd   = {r["group"]: r for r in load("results/strainscan_rerun/current_single_by_depth.tsv")}
bc   = [r for r in load("results/sim_headtohead_build_cost.tsv") if r["ss_build_s"] != "NA"]
ge_build={r["species"]:float(r["build_wall_s"]) for r in load("results/strainge_rerun/simulation_database_build.tsv")}
pt   = load("results/sim_headtohead_profile_sameenv.tsv")
mt   = load("results/sim_headtohead_multi.tsv")
ge  = load("results/strainge_rerun/simulation_single_by_depth.tsv")
isn = load("results/instrain_sim225/by_depth.tsv")
ge_rt = load("results/strainge_rerun/simulation_run_efficiency.tsv")
ge_bd = load("results/strainge_rerun/simulation_database_build.tsv")

def ge_by_depth(depth):
    rs=[float(r["total_wall_s"]) for r in ge_rt if r["kind"]=="multi" and r["depth"]==depth]
    return sorted(rs)[len(rs)//2]

dd = [float(d) for d in DEPTHS if d in bd]
def col(metric, tool): return [float(bd[d][f"{tool}_{metric}"]) for d in DEPTHS if d in bd]

fig = plt.figure(figsize=(7.2, 5.35), layout="constrained")
gs = fig.add_gridspec(2, 3)

def panel_tag(ax, tag):
    ax.text(-0.16, 1.06, tag, transform=ax.transAxes, fontsize=8, fontweight="bold", va="top")

# ---- A-C: accuracy vs depth ----
for j, (metric, title) in enumerate(zip(["precision", "recall", "f1"], ["Precision", "Recall", "F1"])):
    ax = fig.add_subplot(gs[0, j])
    ax.plot(dd, col(metric, "s2b"), "o-", color=S2B, lw=1.2, ms=3.2, label="Strain2bScan")
    ax.plot(dd, col(metric, "ss"), "s--", color=SS, lw=1.2, ms=3.2, label="StrainScan")
    gevals=[float(next(r for r in ge if r["depth"]==d)[metric]) for d in DEPTHS if any(x["depth"]==d for x in ge)]
    ax.plot(dd, gevals, "^-.", color=SG, lw=1.2, ms=3.2, label="StrainGST (0.90 space)")
    isvals=[float(next(r for r in isn if r["group"]==d)["median_"+metric]) for d in DEPTHS]
    ax.plot(dd, isvals, "v:", color=ISN, lw=1.2, ms=3.2, label="inStrain (genome pool)")
    ax.set_xscale("log"); ax.set_xticks(dd); ax.set_xticklabels([str(x) for x in dd])
    ax.set_xlabel("per-strain sequencing depth (×)"); ax.set_ylabel(f"median {title.lower()}")
    ax.set_title(f"Single-species {title.lower()}", fontsize=7); ax.set_ylim(-0.03, 1.12); ax.grid(alpha=0.25, linewidth=.45)

    panel_tag(ax, "ABC"[j])

# ---- D: build time per species (log, sorted) ----
axd = fig.add_subplot(gs[1, 0])
bc.sort(key=lambda r: float(r["ss_build_s"]))
y = np.arange(len(bc))
axd.barh(y - 0.2, [float(r["s2b_build_s"]) for r in bc], 0.4, color=S2B, label="Strain2bScan")
axd.barh(y + 0.2, [float(r["ss_build_s"]) for r in bc], 0.4, color=SS, label="StrainScan")
axd.barh(y + 0.6, [ge_build[r["species"]] for r in bc], 0.4, color=SG, label="StrainGST")
axd.set_yticks(y)
axd.set_yticklabels([r["species"].split("_")[0][0] + ". " + r["species"].split("_")[1] for r in bc], fontsize=5.5, style="italic")
axd.set_xscale("log"); axd.set_xlabel("DB build time (s, log scale)")
axd.set_title("Database build time / species", fontsize=7); axd.grid(alpha=0.25, axis="x", linewidth=.45)
axd.margins(y=0.02)
panel_tag(axd, "D")

# ---- E: same-env profile time vs depth (log) ----
axe = fig.add_subplot(gs[1, 1])
pdd = [float(r["depth"]) for r in pt]
axe.plot(pdd, [float(r["s2b_emu_wall_s"]) for r in pt], "o-", color=S2B, lw=1.2, ms=3.2, label="Strain2bScan")
axe.plot(pdd, [float(r["ss_wall_s"]) for r in pt], "s--", color=SS, lw=1.2, ms=3.2, label="StrainScan")
ge_single={float(r["depth"]):r for r in ge_rt if r["kind"]=="single"}
axe.plot(pdd, [float(ge_single[float(d)]["total_wall_s"]) for d in pdd], "^-.", color=SG, lw=1.2, ms=3.2, label="StrainGST")
axe.set_xscale("log"); axe.set_yscale("log"); axe.set_xticks(pdd); axe.set_xticklabels([str(x) for x in pdd])
axe.set_xlabel("per-strain sequencing depth (×)"); axe.set_ylabel("profile time / sample (s, log)")
axe.set_title("Profiling cost by depth", fontsize=7); axe.grid(alpha=0.25, linewidth=.45)
panel_tag(axe, "E")

# ---- F: multi-species time / community sample (log bars) ----
axf = fig.add_subplot(gs[1, 2])
x = np.arange(len(mt)); w = 0.38
axf.bar(x - w/2, [float(r["s2b_wall_s"]) for r in mt], w, color=S2B, label="Strain2bScan (one pass)")
axf.bar(x + w/2, [float(r["ss_total_wall_s"]) for r in mt], w, color=SS, label="StrainScan ($\\Sigma$ per-species runs)")
axf.bar(x + 1.5*w, [ge_by_depth(r["depth"].replace("depth_","")) for r in mt], w, color=SG, label="StrainGST")
axf.set_yscale("log"); axf.set_xticks(x); axf.set_xticklabels([r["depth"].replace("depth_", "") for r in mt])
axf.set_xlabel("community depth"); axf.set_ylabel("time / community sample (s, log)")
axf.set_title("Multi-species profiling time", fontsize=7); axf.grid(alpha=0.25, axis="y", linewidth=.45)
for i, r in enumerate(mt):
    ratio = float(r["ss_total_wall_s"]) / float(r["s2b_wall_s"])
    axf.annotate(f"{ratio:.0f}×", (i, float(r["ss_total_wall_s"]) * 0.55), ha="center", va="center", fontsize=6, color="#333")
panel_tag(axf, "F")

handles, labels = ax.get_legend_handles_labels()
fig.legend(handles, labels, loc="outside lower center", ncols=4, frameon=False, fontsize=6.2,
           handlelength=1.2, columnspacing=.9)
os.makedirs("figures", exist_ok=True)
fig.savefig("figures/source_panels/sim_headtohead.png", dpi=150, bbox_inches="tight")
fig.savefig("figures/source_panels/sim_headtohead.pdf", bbox_inches="tight")
print("wrote figures/source_panels/sim_headtohead.png + .pdf")
