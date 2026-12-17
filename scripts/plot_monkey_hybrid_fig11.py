#!/usr/bin/env python3
"""Render a data-updated Figure 11 using the hybrid GTDB+MAG monkey panel."""
from __future__ import annotations

import csv
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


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

    fig, axes = plt.subplots(3, 3, figsize=(17, 13.2), layout="constrained", gridspec_kw={"width_ratios": [1, 1.3, 1]})
    plt.rcParams.update({"font.size": 15, "axes.titlesize": 16, "axes.labelsize": 15})

    ax = axes[0, 0]
    width = .27
    comps = [("luminal", "Luminal", "#2878b5"), ("mucosal", "Mucosal", "#f5a623")]
    xpos = np.arange(len(monkeys) * len(regions))
    for j, (comp, label, color) in enumerate(comps):
        vals = [sum(row["monkey_id"] == monkey and row["gi_region"] == region and row["compartment"] == comp for row in gi)
                for monkey in monkeys for region in regions]
        ax.bar(xpos + (j - .5) * width, vals, width, label=label, color=color)
    ax.set_xticks(xpos)
    ax.set_xticklabels([region for _ in monkeys for region in regions], fontsize=9)
    for jj, monkey in enumerate(monkeys):
        cx = 2 + jj * 5
        ax.text(cx, -0.16, monkey, transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=12.5, fontweight="bold")
    ax.set_ylabel("Libraries")
    ax.legend(fontsize=10, handlelength=1.0, loc="upper center", bbox_to_anchor=(0.5, -0.42), ncols=2, framealpha=0.9)
    ax.set_title("A Library counts", fontsize=14)

    ax = axes[0, 1]
    species = sorted(set(prev["luminal"]) | set(prev["mucosal"]),
                     key=lambda sp: -(prev["luminal"].get(sp, 0) + prev["mucosal"].get(sp, 0)))[:15][::-1]
    left = [prev["luminal"].get(sp, 0) / totals["luminal"] for sp in species]
    right = [prev["mucosal"].get(sp, 0) / totals["mucosal"] for sp in species]
    ypos = np.arange(len(species))
    ax.barh(ypos + .2, left, .4, label="Luminal", color="#2878b5")
    ax.barh(ypos - .2, right, .4, label="Mucosal", color="#f5a623")
    ax.set_yticks(ypos); ax.set_yticklabels([x.replace("_", " ") for x in species], fontsize=11.5)
    ax.set_xlabel("Hybrid-panel strain-call prevalence"); ax.legend(fontsize=11, handlelength=1.0, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncols=2, framealpha=0.9)
    ax.set_title("B Species recovery (top 15/18)")

    ax = axes[0, 2]
    top = [x for x in enrichment if x[5] < .05][:12]
    labels_c = [pretty_cluster(x[0]) for x in top][::-1]
    li_vals = [x[1] for x in top][::-1]; other_vals = [x[2] for x in top][::-1]
    ypos = np.arange(len(labels_c))
    ax.scatter(li_vals, ypos + .12, color="#2878b5", label="LI luminal", s=80)
    ax.scatter(other_vals, ypos - .12, color="#f5a623", label="Other luminal", s=80)
    for y, li_v, other_v in zip(ypos, li_vals, other_vals):
        ax.plot([li_v, other_v], [y, y], color="#cccccc", zorder=0)
    ax.set_yticks(ypos); ax.set_yticklabels(labels_c, fontsize=11.5)
    ax.set_xlabel("Cluster prevalence"); ax.legend(fontsize=11, handlelength=1.0, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncols=2, framealpha=0.9)
    ax.set_title("C LI-enriched clusters")

    ax = axes[1, 0]
    ax.hist(paired_jaccards, bins=np.arange(0, 1.05, .1), color="#2878b5")
    ax.set_xlabel("Paired mucosal–luminal Jaccard"); ax.set_ylabel("Matched site pairs")
    ax.set_title(f"D Paired Jaccard (n={len(paired_jaccards)})")

    ax = axes[1, 1]
    if enrichment:
        sig = [x for x in enrichment if x[5] < .05]
        labels_d = [pretty_cluster(x[0]) + f"  \u00b7 {int(round(x[1]*len(li_luminal)))}L/{int(round(x[2]*len(other_luminal)))}O" for x in sig[:12]][::-1]
        qvals = [x[5] for x in sig[:12]][::-1]
        effects = [x[3] for x in sig[:12]][::-1]
        ax.barh(labels_d, effects, color="#2878b5")
        ax.tick_params(axis="y", labelsize=11.5)
        ax.set_xlabel("Prevalence difference (LI − other luminal)")
        ax.set_title("E LI versus other luminal", fontsize=14)

    ax = axes[1, 2]
    labels_f = [pretty_cluster(x[0]) for x in top[:12]][::-1]
    ypos = np.arange(len(labels_f))
    ax.barh(ypos + .2, [x[1] for x in top[:12]][::-1], .4, color="#2878b5", label="LI luminal")
    ax.barh(ypos - .2, [x[2] for x in top[:12]][::-1], .4, color="#f5a623", label="Other luminal")
    ax.set_yticks(ypos); ax.set_yticklabels(labels_f, fontsize=11.5); ax.set_xlabel("Prevalence")
    ax.legend(fontsize=11, handlelength=1.0, loc="upper center", bbox_to_anchor=(0.5, -0.20), ncols=2, framealpha=0.9)
    ax.set_title("F Regional prevalence")

    ax = axes[2, 0]
    order = ["Within monkey", "Same region, cross-compartment", "Same age/site", "Old/young site", "Between regions"]
    vals = [np.mean([x[0] for x in contrasts[k]]) if contrasts[k] else 0 for k in order]
    ns = [len(contrasts[k]) for k in order]
    ax.bar(order, vals, color="#2878b5")
    ax.set_xticks(range(len(order))); ax.set_xticklabels(["Within monkey", "Cross-compartment", "Same age/site", "Old/young site", "Between regions"], rotation=30, ha="right", fontsize=11)
    ax.set_ylabel("Mean dominant-cluster sharing")
    ax.set_ylim(0, max(max(vals) * 1.4, 0.1))
    for i, (v, n) in enumerate(zip(vals, ns)):
        ax.text(i, v + .012, f"{v:.2f}\nn={n}", ha="center", va="bottom",
                fontsize=10.5, linespacing=1.1)
    ax.set_title("G Dominant-cluster sharing", loc="left")

    ax = axes[2, 1]
    # Old/young corresponding sites: dominant vs any-shared, grouped bars.
    labels_h = [f"{region} luminal" for region in regions] + [f"{region} mucosal" for region in regions]
    dom_vals, any_vals = [], []
    for key in [(r, "luminal") for r in regions] + [(r, "mucosal") for r in regions]:
        vals_pair = old_young.get(key, [])
        dom_vals.append(np.mean([x[0] for x in vals_pair]) if vals_pair else 0)
        any_vals.append(np.mean([x[1] for x in vals_pair]) if vals_pair else 0)
    ypos = np.arange(len(labels_h))[::-1]
    bar_h = .38
    ax.barh(ypos + bar_h / 2, dom_vals, height=bar_h, color="#2878b5", label="Dominant")
    ax.barh(ypos - bar_h / 2, any_vals, height=bar_h, color="#f5a623", label="Any shared")
    ax.set_yticks(ypos); ax.set_yticklabels(labels_h, fontsize=11.5)
    ax.set_xlim(0, 1); ax.set_xlabel("Mean sharing")
    ax.legend(fontsize=11, loc="lower right", framealpha=0.9)
    ax.set_title("H Old/young sites")

    ax = axes[2, 2]
    positive_counts = Counter(sample_info[s]["monkey_id"] for s in positive)
    ax.bar(monkeys, [positive_counts.get(m, 0) for m in monkeys], color="#2878b5")
    total_counts = Counter(row["monkey_id"] for row in gi)
    for i, monkey in enumerate(monkeys):
        ax.text(i, positive_counts.get(monkey, 0) + .35,
                f"{positive_counts.get(monkey,0)}/{total_counts[monkey]}", ha="center", fontsize=10.5)
    ax.set_ylim(0, max(positive_counts.get(m, 0) for m in monkeys) * 1.35)
    ax.set_ylabel("Libraries with strain calls"); ax.set_title("I Monkey recovery", fontsize=14, loc="left")
    ax.tick_params(axis="x", labelsize=12)

    fig.suptitle("Rhesus macaque GI cohort: GTDB r226 + study-MAG hybrid panel (128 GI libraries)", fontsize=18, fontweight="bold")
    SOURCE.mkdir(parents=True, exist_ok=True); NUMBERED.mkdir(parents=True, exist_ok=True)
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
