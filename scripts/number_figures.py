#!/usr/bin/env python3
"""Produce the draft-backed numbered figure set.

Outputs are Figures 1-11 and S1-S5 in ``figures/numbered`` and match
``figures/numbered/MANIFEST.tsv``. Single-source figures copy the vector PDF;
multi-source figures are montaged vertically from their source PNGs. Re-run after
regenerating any panel figure.
"""
import os, shutil
from pathlib import Path
from PIL import Image
try:
    import pymupdf
except ImportError:
    pymupdf = None

PAPER = Path(__file__).resolve().parent.parent
FIG = PAPER / "figures/source_panels"
OUT = PAPER / "figures/numbered"; os.makedirs(OUT, exist_ok=True)

MAIN = {
    "01": ["overview"],
    "02": ["mash_2brad_vs_16s"],
    "03": ["fig06_native_2brad_mocks"],
    "04": ["saliva_fig07_species_first"],
    "05": ["sim2025_summary"],
    "06": ["enzyme_sweep"],
    "07": ["sim_headtohead"],
    "08": ["computational_performance"],
    "09": ["fig11_wms_toolcompare"],
    "10": ["saliva_fig08"],
    "11": ["monkey_fig11_hybrid"],
}

SUPP = {
    "S1": ["figS1_reference_quality_containment"], # vector combined reference-quality figure
    "S2": ["mock_msa1002_titration"],
    "S3": ["figS_tree_expansion"],    # DB-expansion cost: 20- vs 28-species combined tree
    "S4": ["gate_calibration"],
    "S5": ["species_expansion"],      # exploratory StrainScan-curated-database comparison
    "S6": ["figS_instrain_derep"],    # non-dereplicated vs dereplicated inStrain reference
}

# Human-readable output labels. By default the source stems are joined with '+';
# these overrides avoid redundant names such as Fig12_fig11_wms_toolcompare.
LABELS = {
    "03": "native_2brad_mocks",
    "04": "real_saliva_timecourse",
    "05": "sim2025_summary",
    "06": "enzyme_ladder",
    "07": "sim_headtohead",
    "08": "computational_performance",
    "09": "wms_toolcompare",
    "10": "paired_saliva_wms_reanalysis",
    "S1": "reference_quality_containment",
    "S3": "tree_expansion",
    "S6": "instrain_derep",
    "S5": "species_expansion_strainscan",
    "11": "monkey_spatial_cohort",
}

def asset(source, ext):
    """Resolve a panel asset, preferring whichever copy was written most recently.

    Some panel scripts write to ``source_panels/<name>/`` and others to the flat
    ``source_panels/<name>.<ext>`` path; picking the newest keeps the numbered set
    in sync without a manual copy step.
    """
    candidates = [f"{FIG}/{source}.{ext}", f"{FIG}/{source}/{source}.{ext}"]
    candidates = [c for c in candidates if os.path.exists(c)]
    if not candidates:
        return None
    return max(candidates, key=os.path.getmtime)


def montage(tag, sources):
    missing = [s for s in sources if not asset(s, "png")]
    if missing:
        raise FileNotFoundError(f"Fig {tag}: missing sources {missing}")
    imgs = [Image.open(asset(s, "png")) for s in sources]
    # normalize each row to a common width, then stack vertically
    W = max(im.width for im in imgs)
    resized = []
    for im in imgs:
        if im.width != W:
            h = int(round(im.height * W / im.width))
            resized.append(im.resize((W, h), Image.LANCZOS))
        else:
            resized.append(im)
    total_h = sum(im.height for im in resized)
    canvas = Image.new("RGB", (W, total_h), (255, 255, 255))
    y = 0
    for im in resized:
        canvas.paste(im, (0, y))
        y += im.height
    label = LABELS.get(tag, "+".join(sources))
    base = f"{OUT}/Fig{tag}_{label}"
    canvas.save(base + ".png", "PNG")
    # PDF: retain vector content for single panels and vector side-by-side montages.
    pdfs = [asset(source, "pdf") for source in sources if asset(source, "pdf")]
    if len(sources) == 1 and pdfs:
        shutil.copy(pdfs[0], base + ".pdf")
    elif len(pdfs) == len(sources) and pymupdf is not None:
        out = pymupdf.open()
        pages = [pymupdf.open(path)[0] for path in pdfs]
        width = sum(page.rect.width for page in pages)
        height = max(page.rect.height for page in pages)
        new_page = out.new_page(width=width, height=height)
        x = 0.0
        for page in pages:
            scale = height / page.rect.height
            target = pymupdf.Rect(x, 0, x + page.rect.width * scale, height)
            new_page.show_pdf_page(target, page.parent, page.number)
            x += target.width
        out.save(base + ".pdf")
        out.close()
        for page in pages:
            page.parent.close()
    else:
        canvas.save(base + ".pdf", "PDF", resolution=150)
    print(f"  Fig {tag}: {len(sources)} panel(s) -> {os.path.basename(base)}.png/.pdf")

print("Main figures:")
for tag, srcs in MAIN.items():
    montage(tag, srcs)
print("Supplementary:")
for tag, srcs in SUPP.items():
    montage(tag, srcs)
print(f"\nnumbered figures -> {OUT}")
