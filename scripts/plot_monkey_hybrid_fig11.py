#!/usr/bin/env python3
"""Render a data-updated Figure 11 using the hybrid GTDB+MAG monkey panel."""
from __future__ import annotations

import csv
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import figstyle as fs


PROJECT = Path("results/species_first_gtdb_20261130")
CALLS = PROJECT / "results/monkey148_hybrid_cap20_mag_gtdb_bcgI.clean.tsv"
METADATA = Path("results/monkey_spatial_148/hpc_outputs/analysis/full_148_20261027/full_148_sample_metadata.tsv")
OUT = PROJECT / "results/monkey_hybrid_fig11_summary.tsv"
SOURCE = Path("figures/source_panels/monkey_fig11_hybrid")
NUMBERED = Path("figures/numbered")


def read_tsv(path, comment=False):
    with path.open() as handle:
        header = handle.readline().lstrip("#").rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle if line.strip()]


def bh(pvals):
    p = np.asarray(pvals); n = len(p); order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(ranked); out[order] = np.minimum(ranked, 1)
    return out


def cluster_uid(row):
    return f'{row["species"]}|{row["cluster"]}'


def pretty_cluster(uid):
    species, cluster = uid.split("|", 1)
    return f"{species.replace('_', ' ')} {cluster}"


def main():
    calls = read_tsv(CALLS, True)
    meta = read_tsv(METADATA)
    gi = [row for row in meta if row["sample_category"] == "GI"]
    call_by_sample = defaultdict(list)
    for row in calls: call_by_sample[row["sample"]].append(row)
    sample_info = {row["sample_id"]: row for row in gi}
    samples = list(sample_info)
    positive = [s for s in samples if s in call_by_sample and len(call_by_sample[s])]

    # A cohort design.
    regions = ["E", "K", "S", "SI", "LI"]
    monkeys = ["O1", "O2", "Y1", "Y2"]
    # B species prevalence by compartment.
    prev = {comp: Counter() for comp in ("luminal", "mucosal")}
    totals = {comp: sum(row["compartment"] == comp for row in gi) for comp in prev}
    for sample in positive:
        comp = sample_info[sample]["compartment"]
        prev[comp].update({row["species"] for row in call_by_sample[sample]})

    # Cluster presence.
    clusters = sorted({cluster_uid(row) for row in calls})
    cluster_presence = {cluster: {sample: False for sample in samples} for cluster in clusters}
    for sample in positive:
        for row in call_by_sample[sample]:
            cluster_presence[cluster_uid(row)][sample] = True

    li_luminal = [s for s in samples if sample_info[s]["gi_region"] == "LI" and sample_info[s]["compartment"] == "luminal"]
    other_luminal = [s for s in samples if sample_info[s]["gi_region"] != "LI" and sample_info[s]["compartment"] == "luminal"]
    enrichment = []
    rng = np.random.default_rng(42)
    labels = np.array([s in set(li_luminal) for s in other_luminal + li_luminal])
    for cluster in clusters:
        x = np.array([cluster_presence[cluster][s] for s in other_luminal + li_luminal])
        if x[labels].sum() < 5 or (~labels).sum() == 0:
            continue
        observed = x[labels].mean() - x[~labels].mean()
        perm = []
        for _ in range(1999):
            perm_labels = rng.permutation(labels)
            perm.append(x[perm_labels].mean() - x[~perm_labels].mean())
        enrichment.append((cluster, x[labels].mean(), x[~labels].mean(), observed,
                           (np.asarray(perm) >= observed).mean()))
    enrichment.sort(key=lambda x: x[3], reverse=True)
    if enrichment:
        q = bh([x[4] for x in enrichment])
        enrichment = [(c, li, other, diff, p, qi) for (c, li, other, diff, p), qi in zip(enrichment, q)]

    # Paired mucosal/luminal Jaccard.
    paired_jaccards = []
    by_base = defaultdict(dict)
    for sample in positive:
        info = sample_info[sample]
        if info["compartment"] not in ("luminal", "mucosal"):
            continue
        base = f"{info['monkey_id']}_{info['gi_region']}_{float(info['position_cm']):g}_{info['compartment'][0]}"
        # Use exact same location excluding compartment when possible.
        candidates = [s for s in positive if sample_info[s]["monkey_id"] == info["monkey_id"] and
                      sample_info[s]["gi_region"] == info["gi_region"] and
                      sample_info[s]["position_cm"] == info["position_cm"] and
                      sample_info[s]["compartment"] != info["compartment"]]
        if candidates:
            by_base[f"{info['monkey_id']}_{info['gi_region']}_{float(info['position_cm']):g}"][info["compartment"]] = sample
    for base, pair in by_base.items():
        if len(pair) == 2:
            left = {cluster_uid(row) for row in call_by_sample[pair["luminal"]]}
            right = {cluster_uid(row) for row in call_by_sample[pair["mucosal"]]}
            paired_jaccards.append(len(left & right) / len(left | right) if left | right else 0)

    # Sharing metrics based on dominant cluster per species.
    dominant = {}
    sets = {}
    for sample in positive:
        grouped = defaultdict(list)
        for row in call_by_sample[sample]: grouped[row["species"]].append(row)
        dominant[sample] = {sp: cluster_uid(max(group, key=lambda row: float(row["abundance"])))
                            for sp, group in grouped.items()}
        sets[sample] = {sp: {cluster_uid(row) for row in group} for sp, group in grouped.items()}
    def pair_metrics(a, b):
        common = set(dominant[a]) & set(dominant[b])
        dom = sum(dominant[a][sp] == dominant[b][sp] for sp in common) / len(common) if common else 0
        all_union = set(); all_inter = set()
        for sp in common:
            all_union |= sets[a][sp] | sets[b][sp]; all_inter |= sets[a][sp] & sets[b][sp]
        any_share = len(all_inter) / len(all_union) if all_union else 0
        return dom, any_share
    contrasts = defaultdict(list)
    old_young = defaultdict(list)
    for a, b in combinations(positive, 2):
        ia, ib = sample_info[a], sample_info[b]
        dom, any_share = pair_metrics(a, b)
        if ia["monkey_id"] == ib["monkey_id"]:
            contrasts["Within monkey"].append((dom, any_share))
        elif ia["compartment"] == ib["compartment"] and ia["gi_region"] == ib["gi_region"]:
            old_age = ia["monkey_id"].startswith("O")
            if old_age == ib["monkey_id"].startswith("O"):
                contrasts["Same age/site"].append((dom, any_share))
            else:
                contrasts["Old/young site"].append((dom, any_share))
                old_young[(ia["gi_region"], ia["compartment"])].append((dom, any_share))
        elif ia["compartment"] == ib["compartment"]:
            contrasts["Between regions"].append((dom, any_share))
        elif ia["gi_region"] == ib["gi_region"]:
            contrasts["Same region, cross-compartment"].append((dom, any_share))

    import matplotlib as mpl
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 6.5,
        "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6,
        "ytick.labelsize": 6, "legend.fontsize": 6,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .6, "xtick.major.width": .6,
        "ytick.major.width": .6, "legend.frameon": False,
    })
    fig, axes = plt.subplots(3, 3, figsize=(fs.mm(176), fs.mm(196)), layout="constrained",
                             gridspec_kw={"width_ratios": [1.24, 1.36, 1.36]})
    BLUE, ORANGE, GREY = "#0F4D92", "#E69F00", "#8C8C8C"

    # A: cohort design as a monkey x region heatmap of library counts.
    ax = axes[0, 0]
    mat = np.array([
        [sum(row["monkey_id"] == m and row["gi_region"] == r for row in gi) for r in regions]
        for m in monkeys])
    im = ax.imshow(mat, cmap="Blues", vmin=0, vmax=mat.max(), aspect="auto")
    ax.set_xticks(range(len(regions)))
    ax.set_xticklabels(regions, fontsize=6)
    ax.set_yticks(range(len(monkeys)))
    ax.set_yticklabels(monkeys, fontsize=6)
    ax.tick_params(length=1.2, width=0.4)
    for i in range(len(monkeys)):
        for j in range(len(regions)):
            val = mat[i, j]
            ax.text(j, i, str(val), ha="center", va="center", fontsize=6,
                    color="white" if val > mat.max() * 0.55 else "#1A1A1A")
    ax.set_xticks(np.arange(-.5, len(regions), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(monkeys), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=.8)
    ax.tick_params(which="minor", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("A Cohort design", loc="left",
                 fontweight="bold", pad=2)

    # B: top-10 species prevalence.
    ax = axes[0, 1]
    species = sorted(set(prev["luminal"]) | set(prev["mucosal"]),
                     key=lambda sp: -(prev["luminal"].get(sp, 0) + prev["mucosal"].get(sp, 0)))[:10][::-1]
    ypos = np.arange(len(species))
    ax.barh(ypos + .19, [prev["luminal"].get(sp, 0) / totals["luminal"] for sp in species], .34, color=BLUE, label="Luminal")
    ax.barh(ypos - .19, [prev["mucosal"].get(sp, 0) / totals["mucosal"] for sp in species], .34, color=ORANGE, label="Mucosal")
    ax.set_yticks(ypos)
    ax.set_yticklabels([sp.replace("_", " ") for sp in species], fontsize=6, style="italic")
    ax.set_xlabel("Call prevalence")
    ax.set_xlim(0, .60)
    ax.set_title("B Species recovery", loc="left", fontweight="bold", pad=8)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.19), ncols=2,
              columnspacing=.8, handlelength=.8, fontsize=6, borderaxespad=0)

    # C: LI-enriched clusters, dumbbell plot.
    ax = axes[0, 2]
    top = [row for row in enrichment if row[5] < .05][:8][::-1]
    ypos = np.arange(len(top))
    for y, row in zip(ypos, top):
        ax.plot([row[2], row[1]], [y, y], color=".82", lw=.6, zorder=1,
                solid_capstyle="round")
    ax.scatter([row[1] for row in top], ypos, s=7, color=BLUE, label="LI luminal", zorder=3)
    ax.scatter([row[2] for row in top], ypos, s=7, color=ORANGE, label="Other", zorder=3)
    ax.set_yticks(ypos)
    ax.set_yticklabels([pretty_cluster(row[0]) for row in top], fontsize=6)
    ax.set_xlim(0, 1.05)
    ax.set_xlabel("Cluster prevalence")
    ax.set_title("C LI-enriched", loc="left", fontweight="bold", pad=8)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.19), ncols=2,
              handlelength=.8, fontsize=6, borderaxespad=0)

    # D: paired compartment Jaccard.
    ax = axes[1, 0]
    ax.hist(paired_jaccards, bins=np.arange(0, 1.05, .10), color=BLUE,
            edgecolor="white", linewidth=.35)
    ax.set_xlabel("Paired Jaccard")
    ax.set_ylabel("Site pairs")
    ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(integer=True, nbins=5))
    ax.set_ylim(0, max(np.histogram(paired_jaccards, bins=np.arange(0, 1.05, .10))[0]) * 1.18)
    ax.set_title("D Paired Jaccard", loc="left", fontweight="bold")

    # E: effect sizes for the significant LI enrichments.
    ax = axes[1, 1]
    sig = [row for row in enrichment if row[5] < .05][:8][::-1]
    ypos = np.arange(len(sig))
    ax.barh(ypos, [row[3] for row in sig], color=BLUE)
    ax.set_yticks(ypos)
    ax.set_yticklabels([pretty_cluster(row[0]) for row in sig], fontsize=6)
    ax.set_xlabel("Prevalence difference")
    ax.set_xlim(0, 1.08)
    ax.set_title("E LI vs other", loc="left", fontweight="bold")

    # F: regional prevalence for the same clusters.
    ax = axes[1, 2]
    ypos = np.arange(len(top))
    ax.barh(ypos + .19, [row[1] for row in top], .34, color=BLUE, label="LI")
    ax.barh(ypos - .19, [row[2] for row in top], .34, color=ORANGE, label="Other")
    ax.set_yticks(ypos)
    ax.set_yticklabels([pretty_cluster(row[0]) for row in top], fontsize=6)
    ax.set_xlabel("Cluster prevalence")
    ax.set_xlim(0, 1.08)
    ax.set_title("F Prevalence", loc="left", fontweight="bold", pad=3)
    ax.legend(loc="lower right", ncols=1, columnspacing=.8, handlelength=.8,
              fontsize=6, borderaxespad=.25, labelspacing=.15,
              frameon=True, facecolor="white", edgecolor="none", framealpha=.95)

    # G: dominant-cluster sharing by contrast.
    ax = axes[2, 0]
    order = ["Within monkey", "Same region, cross-compartment", "Same age/site", "Old/young site", "Between regions"]
    vals = [np.mean([row[0] for row in contrasts[name]]) for name in order]
    ns = [len(contrasts[name]) for name in order]
    sharing_labels = [f"{label}\n{value:.2f} (n={count})" for label, value, count in zip(order, vals, ns)]
    ypos = np.arange(len(order))[::-1]
    ax.barh(ypos, vals, color=BLUE)
    ax.set_yticks(ypos)
    ax.set_yticklabels(sharing_labels, fontsize=6)
    ax.set_xlim(0, .48)
    ax.set_xlabel("Dominant-cluster sharing")
    ax.set_title("G Sharing contrasts", loc="left", fontweight="bold")

    # H: old/young corresponding sites.
    ax = axes[2, 1]
    labels_h = [(region, compartment) for region in regions for compartment in ("luminal", "mucosal")]
    dom_vals = [np.mean([row[0] for row in old_young.get(key, [])]) if old_young.get(key, []) else 0 for key in labels_h]
    any_vals = [np.mean([row[1] for row in old_young.get(key, [])]) if old_young.get(key, []) else 0 for key in labels_h]
    ypos = np.arange(len(labels_h))[::-1]
    ax.barh(ypos + .18, dom_vals, .32, color=BLUE, label="Dominant")
    ax.barh(ypos - .18, any_vals, .32, color=ORANGE, label="Any shared")
    ax.set_yticks(ypos)
    ax.set_yticklabels([f"{region} {comp}" for region, comp in labels_h], fontsize=6)
    ax.set_xlim(0, .34)
    ax.set_xlabel("Mean sharing")
    ax.set_title("H Old/young sites", loc="left", fontweight="bold", pad=8)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncols=2, columnspacing=.8,
              handlelength=.8, fontsize=6, borderaxespad=0)
    for y, key in zip(ypos, labels_h):
        if not old_young.get(key):
            ax.text(.012, y, "no pairs", va="center", fontsize=6, color=".55", style="italic")

    # I: recovery by monkey.
    ax = axes[2, 2]
    positive_counts = Counter(sample_info[sample]["monkey_id"] for sample in positive)
    total_counts = Counter(row["monkey_id"] for row in gi)
    ax.bar(monkeys, [positive_counts.get(monkey, 0) for monkey in monkeys], color=BLUE)
    ax.set_xticks(range(len(monkeys)))
    ax.set_xticklabels(monkeys, fontsize=6)
    for index, monkey in enumerate(monkeys):
        ax.text(index, positive_counts.get(monkey, 0) / 2,
                f"{positive_counts.get(monkey,0)}/{total_counts[monkey]}", rotation=90,
                ha="center", va="center", fontsize=6, color="white")
    ax.set_ylim(0, 27)
    ax.set_ylabel("Positive libraries")
    ax.set_title("I Recovery", loc="left", fontweight="bold")


    SOURCE.mkdir(parents=True, exist_ok=True); NUMBERED.mkdir(parents=True, exist_ok=True)
    fs.fit_width(fig, 176)
    print("DEBUG figsize after fit:", fig.get_size_inches())
    for path in (SOURCE / "monkey_fig11_hybrid.png", NUMBERED / "Fig11_monkey_spatial_cohort.png"):
        fig.savefig(path, dpi=300)
    for path in (SOURCE / "monkey_fig11_hybrid.pdf", NUMBERED / "Fig11_monkey_spatial_cohort.pdf"):
        fig.savefig(path)

    with OUT.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerow(["libraries", len(gi)])
        writer.writerow(["positive_libraries", len(positive)])
        writer.writerow(["clusters", len(clusters)])
        writer.writerow(["species_with_calls", len({row["species"] for row in calls})])
        writer.writerow(["paired_mucosal_luminal_pairs", len(paired_jaccards)])
        writer.writerow(["median_paired_jaccard", np.median(paired_jaccards) if paired_jaccards else 0])
        writer.writerow(["LI_enriched_q_lt_0.05", sum(x[5] < .05 for x in enrichment)])
    print(f"positive={len(positive)}/{len(gi)} clusters={len(clusters)} paired={len(paired_jaccards)}")


if __name__ == "__main__":
    main()
