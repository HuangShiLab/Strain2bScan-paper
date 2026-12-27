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


def save(fig, stem, width_mm: float | None = None, dpi: int = 600, formats=("png", "pdf", "svg")):
    """Save a figure at its physical width in mm. Returns the written paths."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    if width_mm is not None:
        w = mm(width_mm)
        h = fig.get_size_inches()[1] * (w / fig.get_size_inches()[0])
        fig.set_size_inches(w, h)
    written = []
    for ext in formats:
        path = stem.with_suffix("." + ext)
        fig.savefig(path, dpi=dpi)
        written.append(path)
    plt.close(fig)
    return written
