#!/usr/bin/env python3
"""Check manuscript claims against frozen benchmark evidence and tracked tables.

This is a release gate for the primary ATCC mock, runtime, saliva, and cohort claims.
It checks source-derived numbers, forbidden stale phrasing, required qualification,
artifact checksums, figure-manifest checksums, and the primary plotting configuration.
"""
import csv
import hashlib
import json
import math
import re
import statistics
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
errors = []

def fail(msg):
    errors.append(msg)

def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()

def load_tsv(path):
    with (ROOT / path).open() as fh:
        lines = [line for line in fh if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))

def read(*parts):
    return "\n".join((ROOT / p).read_text() for p in parts)

# 1. Frozen configuration and artifact integrity.
full_manuscript = (ROOT / "manuscript/full_manuscript.md").read_text()
if full_manuscript.count("\n## Results\n") != 1:
    fail("assembled manuscript must contain exactly one top-level Results heading")
if re.search(r"^##\s+Results\s*\n+###\s+Results\s*$", full_manuscript, flags=re.M):
    fail("assembled manuscript contains a duplicated nested Results heading")
for heading in ("## Background", "## Results", "## Discussion", "## Conclusions", "## Methods",
                "## Declarations", "## Figure legends", "## Tables", "## References"):
    if full_manuscript.count("\n" + heading + "\n") != 1:
        fail(f"assembled manuscript must contain exactly one {heading!r} heading")
config_path = ROOT / "results/benchmark_configuration.json"
try:
    cfg = json.loads(config_path.read_text())
except Exception as exc:
    fail(f"cannot parse benchmark configuration: {exc}")
    cfg = {}
if cfg.get("configuration_version") != "mock-primary-v1":
    fail("unexpected benchmark configuration version")
for item in cfg.get("derived_evidence", []):
    p = item["path"]
    if not (ROOT / p).exists():
        fail(f"missing frozen evidence: {p}")
    elif sha(p) != item["sha256"]:
        fail(f"checksum mismatch: {p}")
release = cfg.get("strain2bscan", {})
release_archive = release.get("source_archive")
if not release_archive or not (ROOT / release_archive).exists():
    fail("benchmark source archive is missing")
elif sha(release_archive) != release.get("source_archive_sha256"):
    fail("benchmark source archive checksum mismatch")
if release.get("benchmark_tag") != "benchmark-v0.1.0-f26f234":
    fail("unexpected benchmark release tag")
manifest_path = ROOT / "results/mock_benchmark_f26f234/checksums.sha256"
if manifest_path.exists():
    for line in manifest_path.read_text().splitlines():
        if not line.strip():
            continue
        expected, rel = line.split("  ", 1)
        prefix = "results/mock_benchmark_f26f234/"
        if rel.startswith(prefix):
            rel = rel[len(prefix):]
        p = ROOT / "results/mock_benchmark_f26f234" / rel
        if not p.exists():
            fail(f"missing frozen mock artifact: {rel}")
        elif hashlib.sha256(p.read_bytes()).hexdigest() != expected:
            fail(f"checksum mismatch in frozen mock artifact: {rel}")

# Load manifest early for DOCX and integrity checks.
fig_rows = load_tsv("figures/numbered/MANIFEST.tsv")

# 1b. Latest DOCX must contain the 17 current numbered figures.
docx_dir = ROOT / "manuscript"
docx_files = sorted(docx_dir.glob("*.docx"))
if len(docx_files) != 1:
    fail(f"manuscript directory must contain exactly one DOCX; found {len(docx_files)}")
else:
    import zipfile
    try:
        with zipfile.ZipFile(docx_files[0]) as zf:
            media = sorted(n for n in zf.namelist() if n.startswith("word/media/"))
            if len(media) != len(fig_rows):
                fail(f"latest DOCX embeds {len(media)} media files; expected {len(fig_rows)}")
    except Exception as exc:
        fail(f"cannot inspect latest DOCX: {exc}")

# 2. Figure manifest integrity.
for row in fig_rows:
    for ext in ("png", "pdf"):
        p = Path("figures/numbered") / row[ext]
        if not p.exists():
            fail(f"missing numbered figure: {p}")
        elif sha(p) != row[ext + "_sha256"]:
            fail(f"figure checksum mismatch: {p}")

# 3. Recompute source-table ranges used in the revised text.
mock = load_tsv("data/fig6_fig12_metrics.tsv")
def rows(kind=None, mock_name=None, tool=None, variant=None):
    out = []
    for r in mock:
        if kind and r["kind"] != kind: continue
        if mock_name and r["mock"] != mock_name: continue
        if tool and r["tool"] != tool: continue
        if variant and r["variant"] != variant: continue
        out.append(r)
    return out

native = rows("2bRAD", "MSA1002", "Strain2bScan", "164")
low01 = [r for r in native if r["sample"].endswith("0_0.01ng_1")]
low1 = [r for r in native if r["sample"].endswith("0_0.1ng_1")]
host99 = [r for r in rows("WMS", "MSA1002", "Strain2bScan", "164") if r["sample"].endswith("99_100ng_1")]
clean_msa1003 = rows("WMS", "MSA1003", "Strain2bScan", "164")
clean_msa1005 = rows("WMS", "MSA1005", "Strain2bScan", "164")
clean_msa1007 = rows("WMS", "MSA1007", "Strain2bScan", "164")
if len(low01) != 1 or len(low1) != 1 or len(host99) != 1:
    fail("expected exactly one primary native MSA1002 row at 0.01 ng, 0.1 ng, and 99% host")
else:
    expected = {
        "P@1e-4 0.01 ng": float(low01[0]["precision_at_1e_4"]),
        "R@1e-4 0.01 ng": float(low01[0]["recall_at_1e_4"]),
        "F1@1e-4 0.01 ng": float(low01[0]["f1_at_1e_4"]),
        "AUPR 0.01 ng": float(low01[0]["aupr"]),
        "F1@1e-4 0.1 ng": float(low1[0]["f1_at_1e_4"]),
        "F1@1e-4 99% host": float(host99[0]["f1_at_1e_4"]),
        "BC similarity 99% host": 1 - float(host99[0]["bray_curtis"]),
    }
    wanted = {"P@1e-4 0.01 ng": 0.833, "R@1e-4 0.01 ng": 0.500,
              "F1@1e-4 0.01 ng": 0.625, "AUPR 0.01 ng": 0.500,
              "F1@1e-4 0.1 ng": 0.952, "F1@1e-4 99% host": 1.000,
              "BC similarity 99% host": 0.698}
    for k, v in wanted.items():
        if not math.isclose(expected[k], v, abs_tol=5e-4):
            fail(f"source-table mismatch for {k}: got {expected[k]:.4g}, text rule expects {v:.4g}")

for name, rr, lo, hi in [
    ("MSA1003", clean_msa1003, 0.90, 1.00),
    ("MSA1005", clean_msa1005, 0.60, 0.65),
    ("MSA1007", clean_msa1007, 0.70, 0.76),
]:
    f1 = [float(r["f1_at_1e_4"]) for r in rr]
    if len(f1) != 3:
        fail(f"expected 3 primary {name} WMS rows, got {len(f1)}")
    elif min(f1) < lo or max(f1) > hi:
        fail(f"primary {name} WMS F1@1e-4 outside claimed {lo:.2f}-{hi:.2f}: {f1}")

scaling = load_tsv("results/parallel_and_build_scaling.tsv")
speed = {r["metric"]: float(r["speedup"]) for r in scaling if r.get("metric") in {"db_build", "profile_sample4"}}
if not (math.isclose(speed["db_build"], 4.6, abs_tol=0.05) and math.isclose(speed["profile_sample4"], 5.8, abs_tol=0.05)):
    fail(f"scaling table changed: {speed}")
throughput = load_tsv("results/community_throughput.tsv")
tp = [float(r["speedup_x"]) for r in throughput]
if min(tp) != 121 or max(tp) != 146:
    fail(f"community throughput range changed: {min(tp)}-{max(tp)}")
for r in throughput:
    if "projected" not in r.get("strainscan_projected_s", "").lower() and "projected" not in " ".join(r.keys()).lower():
        # The label is in the comments, so absence here is not an error, but text must say projected.
        pass

rerun_species = load_tsv("results/strainscan_rerun/single_by_species.tsv")
rerun_depth = load_tsv("results/strainscan_rerun/single_by_depth.tsv")
rerun_summary = {r["metric"]: int(r["value"]) for r in load_tsv("results/strainscan_rerun/rerun_summary.tsv")}
if rerun_summary != {
    "manifest_single_runs": 1125,
    "published_matched_single_runs": 225,
    "completed_single_runs": 204,
    "paired_native_runs": 204,
    "no_call_published_matched_single_runs": 21,
    "unattempted_full_manifest_single_runs": 900,
    "multi_samples": 12,
    "strainscan_multi_reports": 158,
    "strainscan_multi_expected_reports": 180,
}:
    fail(f"StrainScan rerun coverage summary changed: {rerun_summary}")
if len(rerun_species) != 14 or sum(int(r["n"]) for r in rerun_species) != 204:
    fail("StrainScan rerun species table no longer represents 204 completed pairs across 14 species")
rerun_medians = {
    metric: statistics.median(float(r[metric]) for r in rerun_species)
    for metric in ("s2b_precision", "s2b_recall", "s2b_f1", "ss_precision", "ss_recall", "ss_f1")
}
rerun_expected = {
    "s2b_precision": 1.0, "s2b_recall": 0.73335, "s2b_f1": 0.84445,
    "ss_precision": 1.0, "ss_recall": 0.6666666666666666, "ss_f1": 0.8,
}
for metric, expected in rerun_expected.items():
    if not math.isclose(rerun_medians[metric], expected, abs_tol=5e-5):
        fail(f"StrainScan rerun species median changed for {metric}: {rerun_medians[metric]}")
if [r["group"] for r in rerun_depth] != ["0.5", "1", "3", "5", "10"] or any(
    float(rerun_depth[i]["s2b_recall"]) != 1.0 for i in (2, 3, 4)
):
    fail("StrainScan rerun depth medians no longer support the 3× onset statement")

uncertainty = {r["analysis"] + ":" + r["metric"]: r for r in load_tsv("results/uncertainty_summary.tsv")}
for key, point, lo, hi in [
    ("benchmark_paired_single_species:recall_difference", -0.014212091503267974, -0.06516424248768472, 0.03269825358851674),
    ("benchmark_paired_single_species:f1_difference", -0.022808823529411767, -0.0620185600744285, 0.01289096235922152),
]:
    row = uncertainty.get(key)
    if row is None or any(not math.isclose(float(row[field]), expected, abs_tol=5e-5)
                          for field, expected in (("point", point), ("ci_low", lo), ("ci_high", hi))):
        fail(f"benchmark uncertainty changed unexpectedly: {key}")

current_failure = load_tsv("results/strainscan_rerun/current_failure_as_absence.tsv")
if len(current_failure) != 225 or sum(r["status"] == "no_call" for r in current_failure) != 21:
    fail("current failure-aware sensitivity coverage changed")

resolution = {r["species"]: r for r in load_tsv("results/strainscan_rerun/database_cluster_resolution.tsv")}
if len(resolution) != 15 or resolution["Salmonella_enterica"]["s2b_0.95_clusters"] != "19" or resolution["Salmonella_enterica"]["strainscan_0.95_clusters"] != "12":
    fail("database-resolution audit no longer supports Table 1 cluster-count columns")

public_runs = load_tsv("results/realworld_cohort_benchmark/public_run_manifest.tsv")
if len(public_runs) != 22 or len({r["run"] for r in public_runs}) != 22:
    fail("public-run manifest no longer enumerates 22 unique runs")
p08 = {r["run"]: r["condition_or_site"] for r in public_runs if r["project"] == "PRJNA1191223"}
expected_p08 = {
    "SRR32121885": "preterm infant P08 stool W1",
    "SRR32121884": "preterm infant P08 stool W2",
    "SRR32121883": "preterm infant P08 stool W3",
}
if p08 != expected_p08:
    fail(f"P08 accession-to-week mapping changed: {p08}")
body_panel = load_tsv("results/realworld_cohort_benchmark/PRJNA1517970_body_site_panel.tsv")
if len(body_panel) != 13 or sum(int(r["genomes"]) for r in body_panel) != 74:
    fail("PRJNA1517970 body-site panel no longer contains 74 genomes across 13 species")
instrain_provenance = (ROOT / "results/mock_benchmark_f26f234/instrain_provenance.txt").read_text()
if "package: inStrain 1.9.1" not in instrain_provenance or "popANI_reference >= 0.99999" not in instrain_provenance:
    fail("inStrain provenance lacks archived version and call filters")

current_rows = load_tsv("results/strainscan_rerun/current_single_persample.tsv")
current_species = load_tsv("results/strainscan_rerun/current_single_by_species.tsv")
if len(current_rows) != 225 or len(current_species) != 14:
    fail(f"current regression coverage changed: {len(current_rows)} rows, {len(current_species)} species")
current_metrics = {
    metric: statistics.median(float(row[metric]) for row in current_species)
    for metric in ("s2b_precision", "s2b_recall", "s2b_f1", "ss_precision", "ss_recall", "ss_f1")
}
current_expected = {
    "s2b_precision": 1.0, "s2b_recall": 1.0, "s2b_f1": 1.0,
    "ss_precision": 1.0, "ss_recall": 0.6666666666666666, "ss_f1": 0.8,
}
for metric, expected in current_expected.items():
    if not math.isclose(current_metrics[metric], expected, abs_tol=5e-5):
        fail(f"current regression species median changed for {metric}: {current_metrics[metric]}")
current_uncertainty = {row["analysis"]: row for row in load_tsv("results/strainscan_rerun/current_uncertainty_summary.tsv")}
for key, point, lo, hi in [
    ("current_completed_single_species:recall_difference", 0.06290849673202614, -0.036842325663404736, 0.13282051282051283),
    ("current_completed_single_species:f1_difference", 0.005030345471521942, -0.09071670840053193, 0.06913690499345183),
    ("current_failure_as_absence:recall_difference", 0.12711111111111112, 0.0066666666666666706, 0.24800370370370337),
]:
    row = current_uncertainty.get(key)
    if row is None or any(not math.isclose(float(row[field]), expected, abs_tol=5e-9)
                          for field, expected in (("point", point), ("ci_low", lo), ("ci_high", hi))):
        fail(f"current regression uncertainty changed: {key}")
strainge_sim=list(csv.DictReader(open(ROOT/"results/strainge_rerun/simulation_persample.tsv"),delimiter="\t"))
strainge_mock=list(csv.DictReader(open(ROOT/"results/strainge_rerun/mock_persample.tsv"),delimiter="\t"))
if sum(r["kind"]=="single" and r["status"]=="completed" for r in strainge_sim)!=225 or sum(r["kind"]=="multi" and r["status"]=="completed" for r in strainge_sim)!=12:
 fail("StrainGE simulation completion counts changed")
if len(strainge_mock)!=4 or any(r["status"]!="completed" for r in strainge_mock):
 fail("StrainGE ATCC completion counts changed")
current_checksum_manifest=ROOT/"results/strainscan_rerun/current_checksums.sha256"
for line in current_checksum_manifest.read_text().splitlines():
 expected,rel=line.split("  ",1);p=ROOT/rel
 if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:
  fail(f"current regression checksum failed: {rel}")

current_multi = load_tsv("results/strainscan_rerun/current_multi_by_depth.tsv")
if [row["group"] for row in current_multi] != ["low", "med", "high"] or any(
        int(row["n"]) != 4 for row in current_multi):
    fail("current multi-species regression coverage changed")

plot_sim = (ROOT / "scripts/plot_sim_headtohead.py").read_text()
if "results/strainscan_rerun/current_single_by_depth.tsv" not in plot_sim:
    fail("Figure 10 accuracy panels do not read the current regression table")
if "results/sim_headtohead_single_by_depth.tsv" in plot_sim:
    fail("Figure 10 accuracy panels still read the superseded aggregate table")
checkpoint = (ROOT / "results/strainscan_rerun/checksums.sha256")
if checkpoint.exists():
    for line in checkpoint.read_text().splitlines():
        expected, rel = line.split("  ", 1)
        p = ROOT / "results/strainscan_rerun" / rel
        if not p.exists():
            fail(f"missing archived StrainScan rerun artifact: {rel}")
        elif hashlib.sha256(p.read_bytes()).hexdigest() != expected:
            fail(f"checksum mismatch in archived StrainScan rerun artifact: {rel}")

rerun_text = " ".join(((ROOT / "manuscript/results.md").read_text() + (ROOT / "manuscript/abstract.md").read_text()).split())
for phrase in ("+0.063", "+0.005", "+0.127", "0.007 to 0.248", "included zero", "non-monotonic"):
    if phrase not in rerun_text:
        fail(f"required rerun-qualified claim absent: {phrase!r}")

saliva_ml = load_tsv("results/saliva_temporal_ml.tsv")
ml = {r["metric"]: r["strain"] for r in saliva_ml}
if ml.get("leave_one_timepoint_out_subject_accuracy") != "1.0000" or ml.get("n_subjects") != "8":
    fail(f"unexpected saliva temporal ML table: {ml}")
concordance = load_tsv("results/saliva_concordance.tsv")
if len(concordance) != 3 or sum(int(r["wms_confirmed_by_2brad"]) for r in concordance) != 65:
    fail("saliva concordance table no longer supports the three-sample 65/65 statement")
abundance = {r["group"]: r for r in load_tsv("results/wms32_rebuild/shared_native_abundance_summary.tsv")}
if abundance.get("shared", {}).get("n_calls") != "495" or abundance.get("native_only", {}).get("n_calls") != "873":
    fail("full-depth saliva shared/native-only call counts changed")
if not math.isclose(float(abundance["shared"]["median_sample_fraction"]), 1.6e-5, abs_tol=5e-7) or \
   not math.isclose(float(abundance["native_only"]["median_sample_fraction"]), 5e-6, abs_tol=5e-7) or \
   not math.isclose(float(abundance["paired_per_sample_median_wilcoxon_p"]["median_sample_fraction"]), 6.685266271233559e-05, abs_tol=1e-8):
    fail("full-depth saliva abundance summary changed unexpectedly")
class_abundance={(r["modality"],r["group"]):r for r in load_tsv("results/wms32_rebuild/call_class_abundance_summary.tsv")}
expected_class={
 ("WMS","shared"):("495","0.8520444600915353"),
 ("WMS","WMS_only"):("1992","0.1479555399084647"),
 ("native_2bRAD","shared"):("495","0.7338182158754242"),
 ("native_2bRAD","native_only"):("873","0.26618178412457577"),
}
for key,(n_calls,detected_fraction) in expected_class.items():
 row=class_abundance.get(key)
 if row is None or row["n_calls"]!=n_calls or not math.isclose(float(row["fraction_of_modality_detected_abundance"]),float(detected_fraction),abs_tol=5e-12):
  fail(f"full-depth saliva call-class abundance changed: {key}")
saliva_uncertainty = {r["metric"]: r for r in load_tsv("results/uncertainty_summary.tsv")
                      if r["analysis"] == "saliva_leave_one_timepoint_out"}
for metric, point, lo, hi in (
    ("strain_accuracy", 1.0, 1.0, 1.0),
    ("species_accuracy", 0.78125, 0.5625, 1.0),
    ("strain_minus_species_accuracy", 0.21875, 0.0, 0.4375),
):
    row = saliva_uncertainty.get(metric)
    if row is None or any(not math.isclose(float(row[field]), expected, abs_tol=5e-9)
                          for field, expected in (("point", point), ("ci_low", lo), ("ci_high", hi))):
        fail(f"saliva classifier uncertainty changed for {metric}")
wms_full = json.loads((ROOT / "results/wms32_rebuild/full_wms_profile_summary.json").read_text())
wms_expected = {
    "n_samples": 32,
    "wms_calls": 2487,
    "median_wms_calls_per_sample": 79.0,
    "native_calls": 1368,
    "median_native_calls_per_sample": 35.5,
    "wms_calls_shared_with_native": 495,
    "native_calls_shared_with_wms": 495,
}
if any(wms_full.get(k) != v for k, v in wms_expected.items()):
    fail("full-depth WMS rebuild summary no longer supports the manuscript statement")
if not math.isclose(wms_full["wms_calls_shared_fraction"], 495 / 2487, abs_tol=5e-9):
    fail("full-depth WMS shared fraction changed")
if not math.isclose(wms_full["native_calls_shared_fraction"], 495 / 1368, abs_tol=5e-9):
    fail("full-depth WMS native recovery fraction changed")
wms_checksums = ROOT / "results/wms32_rebuild/checksums.sha256"
for line in wms_checksums.read_text().splitlines():
    expected, rel = line.split("  ", 1)
    p = ROOT / "results/wms32_rebuild" / rel
if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest() != expected:
        fail(f"full-depth WMS rebuild artifact changed: {rel}")
enzyme_rows = load_tsv("results/enzyme_sweep_225/persample.tsv")
if len(enzyme_rows) != 1125:
    fail("enzyme-sweep row count changed")
enzyme_archive = ROOT / "results/enzyme_sweep_225/predictions.tar.gz"
enzyme_archive_hashes = {}
if enzyme_archive.exists():
    with tarfile.open(enzyme_archive, "r:gz") as archive:
        for member in archive:
            if member.isfile():
                reader = archive.extractfile(member)
                enzyme_archive_hashes[member.name] = hashlib.sha256(reader.read()).hexdigest()
for row in enzyme_rows:
    expected_path = (ROOT / "work/enzyme_sweep_225/predictions" /
                     f"enzymes_{row['enzyme_count']}/{row['sample']}.pred")
    if Path(row["prediction"]) != expected_path.relative_to(ROOT):
        fail(f"enzyme-sweep prediction path mismatch: {row['sample']}")
    p = ROOT / row["prediction"]
    prediction_name = "/".join(p.relative_to(ROOT).parts[-3:])
    if p.exists():
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
    elif prediction_name in enzyme_archive_hashes:
        actual = enzyme_archive_hashes[prediction_name]
    else:
        actual = None
    if actual != row["prediction_sha256"]:
        fail(f"enzyme-sweep prediction hash mismatch: {row['sample']}")
enzyme_checksums = ROOT / "results/enzyme_sweep_225/checksums.sha256"
for line in enzyme_checksums.read_text().splitlines():
    expected, rel = line.split("  ", 1)
    p = ROOT / "results/enzyme_sweep_225" / rel
    if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest() != expected:
        fail(f"enzyme-sweep archived artifact changed: {rel}")
mock_metrics_checksum = (ROOT / "results/mock_benchmark_f26f234/mock_metrics_checksums.sha256").read_text().split()[0]
mock_metrics = ROOT / "results/mock_benchmark_f26f234/fig6_fig12_metrics.tsv"
if not mock_metrics.exists() or hashlib.sha256(mock_metrics.read_bytes()).hexdigest() != mock_metrics_checksum:
    fail("frozen mock metric table checksum mismatch")
mock_rows = load_tsv("results/mock_benchmark_f26f234/fig6_fig12_metrics.tsv")
mock_index = {(r["kind"], r["mock"], r["sample"], r["tool"], r["variant"]): r for r in mock_rows}
mock_expected = {
    ("2bRAD", "MSA1002", "BcgI_MSA1002_0_0.1ng_1", "Strain2bScan", "164"): ("0.9091", "1.0", "0.9524", "1.0"),
    ("2bRAD", "MSA1002", "BcgI_MSA1002_90_100ng_1", "Strain2bScan", "164"): ("0.9524", "1.0", "0.9756", "1.0"),
    ("2bRAD", "MSA1002", "BcgI_MSA1002_95_100ng_1", "Strain2bScan", "164"): ("1.0", "1.0", "1.0", "1.0"),
    ("2bRAD", "MSA1002", "BcgI_MSA1002_99_100ng_1", "Strain2bScan", "164"): ("1.0", "1.0", "1.0", "1.0"),
    ("WMS", "MSA1002", "WMS_MSA1002_99_100ng_1", "StrainScan", "-"): ("1.0", "0.05", "0.0952", "1.0"),
    ("WMS", "MSA1002", "WMS_MSA1002_99_100ng_1", "inStrain", "derep98"): ("1.0", "0.2", "0.3333", "0.2"),
}
for key, expected in mock_expected.items():
    row = mock_index.get(key)
    if row is None:
        fail(f"mock metric row missing: {key}")
        continue
    for field, value in zip(("precision_at_1e_4", "recall_at_1e_4", "f1_at_1e_4", "aupr"), expected):
        if value is not None and row[field] != value:
            fail(f"mock metric changed for {key}: {field}")
sameenv = {r["depth"]: r for r in load_tsv("results/sim_headtohead_profile_sameenv.tsv")}
sameenv_expected = {
    "0.5": ("40", "1.000/0.600/0.708", "1.000/0.667/0.800", "37", "0.160 s / 21.1 MiB", "5.300 s / 830.9 MiB"),
    "10": ("41", "1.000/1.000/1.000", "1.000/1.000/1.000", "38", "1.655 s / 160.7 MiB", "6.915 s / 831.8 MiB"),
}
table2 = (ROOT / "manuscript/tables.md").read_text()
for depth, expected in sameenv_expected.items():
    row = sameenv[depth]
    if int(row["n"]) != int(expected[3]) or not math.isclose(float(row["s2b_emu_wall_s"]), float(expected[4].split(" s")[0]), abs_tol=5e-9):
        fail(f"Table 2 same-container source changed at depth {depth}")
    if expected[1] not in table2 or expected[2] not in table2 or expected[4] not in table2 or expected[5] not in table2:
        fail(f"Table 2 values no longer match source at depth {depth}")
gst_multi = {r["depth"]: r for r in load_tsv("results/strainge_rerun/simulation_multi_by_depth.tsv")}
current_multi = {r["group"]: r for r in load_tsv("results/strainscan_rerun/current_multi_by_depth.tsv")}
old_multi = {r["group"]: r for r in load_tsv("results/strainscan_rerun/multi_by_depth.tsv")}
if current_multi["low"]["s2b_f1"] != "0.6990883740883741" or old_multi["low"]["ss_f1"] != "0.7979419191919191" or gst_multi["low"]["f1"] != "0.9436293436293437":
    fail("Table 3 low-depth accuracy source changed")
if "0.748/0.667/0.699" not in (ROOT / "manuscript/tables.md").read_text():
    fail("Table 3 current Strain2bScan low-depth accuracy absent")
isolate = load_tsv("results/realworld_cohort_benchmark/isolate_validation_scorecard.tsv")
if len(isolate) != 6 or sum(r["correct"] == "True" for r in isolate) != 6:
    fail("isolate scorecard no longer supports the 6/6 self-call statement")

# 4. Primary plotting configuration.
plot = (ROOT / "scripts/plot_figs_h.py").read_text()
wms_start = plot.index("def build_wms():")
wms_end = plot.index("# ---------------- assemble Fig 6")
wms_block = plot[wms_start:wms_end]
brad_start = plot.index("def build_brad():")
brad_end = plot.index("# ---------------- assemble Fig S")
brad_block = plot[brad_start:brad_end]
if "Strain2bScan-port" in wms_block:
    fail("primary Figure 11 includes non-primary Strain2bScan-port rows")
if '"120"' in brad_block:
    fail("primary Figure 6 includes 20-species tree rows")
if '"120"' in wms_block:
    fail("primary Figure 11 includes 20-species tree rows")
if "164-tracegap" in wms_block:
    fail("primary Figure 11 includes trace-gap rows")

# 5. Required and forbidden manuscript phrasing.
text = read("manuscript/abstract.md", "manuscript/results.md", "manuscript/methods.md",
            "manuscript/discussion.md", "manuscript/figures.md",
            "manuscript/figure_legends_detailed.md")
required = [
    "250 bp", "ART", "error-modelled", "F1 = 0.952", "AUPR = 1.0",
    "Native-only calls were lower abundance", "full-depth paired", "sample fraction",
    "panel/read compatibility",
    "121–146", "projected", "8 subjects",
]
for phrase in required:
    if phrase not in text:
        fail(f"required qualified claim absent from modular manuscript: {phrase!r}")
forbidden = [
    "error-free 150 bp", "150 bp paired-end", "Strain2bScan and StrainScan F1 = 1.0",
    "all three tools performed well", "confirmed by native", "130–146", "8.5×", "6.5×",
    "recovered all six", "all strains from\nthe ATCC mocks", "inStrain 1.10.0", "146 genomes",
]
for phrase in forbidden:
    if phrase in text:
        fail(f"stale or unsupported phrasing still present: {phrase!r}")
for p in ("manuscript/abstract.md", "manuscript/results.md", "manuscript/discussion.md"):
    doc = (ROOT / p).read_text()
    for phrase in ("confirmed", "validated"):
        if phrase in doc:
            fail(f"unqualified validation language in {p}: {phrase!r}")

if errors:
    print("MANUSCRIPT CLAIM CHECK FAILED", file=sys.stderr)
    for e in errors:
        print(f" - {e}", file=sys.stderr)
    sys.exit(1)
print("Manuscript claim check passed: frozen artifacts, source-derived numbers, primary figures, and qualified claims are consistent.")
