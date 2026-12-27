#!/usr/bin/env python3
"""Shared publication figure style for the Strain2bScan manuscript.

Implements the house style used across the rebuilt figure set:
  * 183 mm (double-column) or 88 mm (single-column) target widths
  * Arial/Helvetica/DejaVu Sans stack, 7 pt base type at 183 mm
  * left/bottom spines only, 0.6 pt, outward ticks
  * one restrained palette with a colorblind-safe accent set
  * vector PDF + 600 dpi PNG + editable SVG export

Palette semantics (kept stable across every figure):
  Strain2bScan  -> blue_main
  StrainScan    -> neutral dark
  StrainGST     -> green
  inStrain      -> purple
  truth/baseline -> light neutral
  failure/decoy  -> red
"""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt


PALETTE = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "blue_light": "#9FC3E8",
    "green": "#4C9A4C",
    "green_light": "#A8D5A8",
    "red": "#B64342",
    "red_light": "#E9A6A1",
    "orange": "#E69F00",
    "purple": "#7B5EA7",
    "teal": "#2A8C8C",
    "ink": "#1A1A1A",
    "muted": "#5F5F5F",
    "neutral": "#8C8C8C",
    "neutral_light": "#CFCECE",
    "grid": "#E6E6E6",
}

# Tool -> colour mapping used by every comparative panel.
TOOL_COLOR = {
    "Strain2bScan": PALETTE["blue_main"],
    "S2B": PALETTE["blue_main"],
    "StrainScan": PALETTE["neutral"],
    "StrainGST": PALETTE["green"],
    "inStrain": PALETTE["purple"],
}

TOOL_MARKER = {
    "Strain2bScan": "o",
    "StrainScan": "s",
    "StrainGST": "^",
    "inStrain": "v",
}


def setup(font_size: float = 7.0) -> None:
    """Apply the manuscript rcParams. Call once before creating figures."""
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "font.size": font_size,
        "axes.titlesize": font_size,
        "axes.labelsize": font_size,
        "xtick.labelsize": font_size - 0.5,
        "ytick.labelsize": font_size - 0.5,
        "legend.fontsize": font_size - 1.0,
        "axes.linewidth": 0.6,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.major.size": 2.4,
        "ytick.major.size": 2.4,
        "xtick.minor.size": 1.3,
        "ytick.minor.size": 1.3,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "legend.frameon": False,
        "legend.handlelength": 1.4,
        "legend.handletextpad": 0.5,
        "legend.labelspacing": 0.3,
        "legend.borderaxespad": 0.2,
        "lines.linewidth": 1.0,
        "lines.markersize": 3.0,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
        "figure.dpi": 150,
    })


def panel_label(ax, letter: str, x: float = -0.13, y: float = 1.06, size: float = 8.0) -> None:
    """Bold panel letter at the top-left of an axes."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=size, fontweight="bold",
            ha="left", va="bottom", color=PALETTE["ink"])


def light_grid(ax, axis: str = "y") -> None:
    """Very light grid that survives print without competing with data."""
    ax.grid(True, axis=axis, color=PALETTE["grid"], linewidth=0.4, zorder=0)
    ax.set_axisbelow(True)


def mm(value: float) -> float:
    """Millimetres to inches."""
    return value / 25.4


def _pdf_width_mm(path: Path) -> float:
    """Physical width in mm of the first page of a PDF.

    Uses PyMuPDF when available and falls back to reading the MediaBox directly,
    so figure scripts do not depend on an optional package.
    """
    try:
        import pymupdf as _pdf
    except ImportError:  # pragma: no cover - optional dependency
        try:
            import fitz as _pdf
        except ImportError:
            _pdf = None
    if _pdf is not None:
        with _pdf.open(path) as doc:
            return doc[0].rect.width / 72 * 25.4

    import re

    data = Path(path).read_bytes()
    m = re.search(rb"/MediaBox\s*\[\s*([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", data)
    if not m:
        return float("nan")
    return (float(m.group(3)) - float(m.group(1))) / 72 * 25.4


def fit_width(fig, width_mm: float, probe=None, dpi: int = 600,
              tolerance_mm: float = 0.35, max_iter: int = 12) -> float:
    """Resize the canvas so the tight-bbox export is exactly ``width_mm``.

    ``savefig.bbox='tight'`` crops to the artists, so tick labels or annotations
    that reach outside the canvas make the exported figure wider than requested
    and the journal then shrinks the whole panel (and every letter with it).  The
    canvas is resized iteratively until the exported width matches the target.
    Returns the achieved width in mm.
    """
    import tempfile

    orig_w = fig.get_size_inches()[0]
    orig_h = fig.get_size_inches()[1]
    cur = float(width_mm)
    probe = Path(probe) if probe else Path(tempfile.mkdtemp()) / "_probe.pdf"
    probe.parent.mkdir(parents=True, exist_ok=True)
    for _ in range(max_iter):
        fig.set_size_inches(mm(cur), orig_h * cur / (orig_w * 25.4))
        fig.savefig(probe, dpi=dpi)
        out_w = _pdf_width_mm(probe)
        if not out_w == out_w:  # no PDF reader available
            break
        if abs(out_w - width_mm) <= tolerance_mm:
            break
        cur *= width_mm / out_w
    return cur


def save(fig, stem, width_mm: float | None = None, dpi: int = 600,
         formats=("png", "pdf", "svg"), fit_target: bool = True):
    """Save a figure at an exact physical width in mm. Returns the written paths."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    if width_mm is not None:
        if fit_target:
            fit_width(fig, width_mm, probe=stem.with_suffix(".pdf"), dpi=dpi)
        else:
            orig_w = fig.get_size_inches()[0]
            fig.set_size_inches(mm(width_mm), fig.get_size_inches()[1] * mm(width_mm) / orig_w)
    written = []
    for ext in formats:
        path = stem.with_suffix("." + ext)
        fig.savefig(path, dpi=dpi)
        written.append(path)
    plt.close(fig)
    return written
