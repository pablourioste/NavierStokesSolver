"""
nsplot.py — shared figure style and I/O for every plotter in this folder.

Style
    apply_style()   LaTeX (Computer Modern) typesetting, journal-style axes.
                    Falls back to matplotlib's Computer Modern mathtext if no
                    LaTeX installation is found.
    save(fig, ...)  writes <name>.pdf (vector, for LaTeX documents) and
                    <name>.png (300 dpi, for the README / slides).

Output layout (validated runs of the original driver)
    output/<scenario>/mesh/                    mesh_P/U/V.vtk, obstacle_mask.vtk
    output/<scenario>/<Re_N|Ra_N>/fields/      VTK fields
    output/<scenario>/<Re_N|Ra_N>/data/        CSV profiles / metrics
    output/<scenario>/<Re_N|Ra_N>/figures/     per-case figures (plotters)
    output/<scenario>/figures/                 cross-case figures (plotters)

Staggered fields
    load_staggered() reads pressure/u/v(/temperature) VTK files and places each
    unknown at its true MAC-grid location (u on vertical faces, v on horizontal
    faces, p and T at cell centres). stream_function() and vorticity() are the
    exact discrete operators on that grid, so no interpolation is involved.
"""
import os
import re
import shutil
import sys
from dataclasses import dataclass

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from nsflow.staggered import (StaggeredField, load_staggered, read_vtk,  # noqa: E402,F401
                              stream_function, vorticity)

PLOTTERS_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(PLOTTERS_DIR)
OUTPUT_ROOT = os.path.join(PROJECT_ROOT, "output")

# Width of the text block of an A4 thesis with ~2.5 cm margins. Figures are
# drawn at this physical size so that, included with width=\textwidth, the
# fonts come out at the document's own 9-10 pt size (no rescaling).
TEXTWIDTH = 6.3  # in

# Diverging map for signed fields (vorticity, pressure, lift): two hues and
# a neutral midpoint.
CMAP_DIVERGING = "RdBu_r"


def _truncate(cmap_name, lo, hi, n=256):
    base = plt.get_cmap(cmap_name)
    return LinearSegmentedColormap.from_list(
        f"{cmap_name}_{lo:.2f}_{hi:.2f}", base(np.linspace(lo, hi, n)))


# Single-hue sequential map for ordered parameters (Re, Ra). The palest end is
# cut off so that every curve keeps enough contrast against a white page.
CMAP_SEQUENTIAL = _truncate("Blues", 0.38, 1.0)
CMAP_THERMAL = "RdBu_r"   # hot (red) wall on the left, cold (blue) on the right

# Marker shapes cycled alongside the sequential colour, so series stay
# distinguishable in grayscale print and for colour-blind readers.
MARKERS = ["o", "s", "^", "D", "v", "p", "h", "<", ">"]


def apply_style():
    has_latex = shutil.which("latex") is not None and shutil.which("dvipng") is not None
    rc = {
        "font.family": "serif",
        "font.size": 9,
        "axes.labelsize": 9,
        "axes.titlesize": 9,
        "legend.fontsize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.linewidth": 0.6,
        "axes.titlepad": 4,
        "axes.labelpad": 2,
        "lines.linewidth": 1.0,
        "lines.markersize": 3.5,
        "lines.markeredgewidth": 0.6,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.minor.size": 1.6,
        "ytick.minor.size": 1.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.major.pad": 2.5,
        "ytick.major.pad": 2.5,
        "axes.grid": False,
        "legend.frameon": False,
        "legend.handlelength": 1.8,
        "legend.borderaxespad": 0.3,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.formatter.use_mathtext": True,
        "axes.unicode_minus": True,
    }
    if has_latex:
        rc.update({
            "text.usetex": True,
            "font.serif": ["Computer Modern Roman"],
            "text.latex.preamble": r"\usepackage{amsmath}\usepackage{bm}",
        })
    else:
        rc.update({
            "text.usetex": False,
            "mathtext.fontset": "cm",
            "font.serif": ["CMU Serif", "Latin Modern Roman", "DejaVu Serif"],
        })
    mpl.rcParams.update(rc)


def save(fig, out_dir, name):
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.join(out_dir, name)
    fig.savefig(stem + ".pdf")
    fig.savefig(stem + ".png", dpi=300)
    plt.close(fig)
    print(f"  {os.path.relpath(stem, PROJECT_ROOT)}.{{pdf,png}}")


def plain_axes(ax):
    """Field plots: no minor ticks, ticks only at domain bounds and centre."""
    ax.minorticks_off()
    ax.set_aspect("equal")


def colorbar(fig, mappable, ax, label, ticks=None):
    """Colour bar exactly as tall as `ax`, placed just to its right."""
    ax.apply_aspect()
    w_in = ax.get_position().width * fig.get_figwidth()
    cax = ax.inset_axes([1.0 + 0.06 / w_in, 0.0, 0.075 / w_in, 1.0])
    cb = fig.colorbar(mappable, cax=cax, ticks=ticks)
    cb.set_label(label)
    cb.ax.tick_params(which="both", direction="in", width=0.5, length=2.5, right=True, left=False)
    cb.ax.minorticks_off()
    cb.outline.set_linewidth(0.5)
    return cb


def unit_ticks(ax):
    """Ticks at 0, 1/2, 1 labelled without trailing zeros (no clash at the
    origin corner)."""
    ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])


def top_of(fig, axes):
    """Top edge (figure fraction) of a set of axes after aspect is applied."""
    tops = []
    for ax in np.ravel(axes):
        if ax.get_visible():
            ax.apply_aspect()
            tops.append(ax.get_position().y1)
    return max(tops)


def heading(fig, axes, text, gap=0.30):
    """Figure heading placed `gap` inches above the top of `axes` (clears
    panel titles), instead of matplotlib's fixed suptitle position."""
    fig.text(0.5, top_of(fig, axes) + gap / fig.get_figheight(), text,
             ha="center", va="bottom", fontsize=9)


def legend_above(fig, axes, handles, ncol, gap=0.22):
    """Figure legend centred `gap` inches above the top of `axes`."""
    return fig.legend(handles=handles, loc="lower center", ncol=ncol,
                      bbox_to_anchor=(0.5, top_of(fig, axes) + gap / fig.get_figheight()),
                      columnspacing=1.4)


def panel_title(ax, letter, text):
    ax.set_title(rf"({letter}) {text}", loc="left")


def sci_tex(x):
    """1e4 -> 10^{4}, 2.5e5 -> 2.5\\times10^{5} (LaTeX, no $)."""
    exp = int(np.floor(np.log10(abs(x))))
    mant = x / 10 ** exp
    if abs(mant - 1.0) < 1e-9:
        return rf"10^{{{exp}}}"
    return rf"{mant:g}\times 10^{{{exp}}}"


# =============================================================================
# Case discovery
# =============================================================================
def scenario_dir(scenario):
    return os.path.join(OUTPUT_ROOT, scenario)


def list_cases(scenario, prefix):
    """Sorted numeric values of output/<scenario>/<prefix>_<N>/ folders."""
    root = scenario_dir(scenario)
    if not os.path.isdir(root):
        return []
    vals = []
    for name in os.listdir(root):
        m = re.fullmatch(rf"{prefix}_(\d+)", name)
        if m and os.path.isdir(os.path.join(root, name)):
            vals.append(int(m.group(1)))
    return sorted(vals)


@dataclass
class CasePaths:
    root: str

    @property
    def fields(self):
        return os.path.join(self.root, "fields")

    @property
    def data(self):
        return os.path.join(self.root, "data")

    @property
    def figures(self):
        return os.path.join(self.root, "figures")


def case_paths(scenario, prefix, value):
    return CasePaths(os.path.join(scenario_dir(scenario), f"{prefix}_{value}"))


# =============================================================================
# Derived quantities
# =============================================================================
def vortex_centre(psi, xf, yf, sign=-1):
    """Location and value of the extremum of psi (min for sign=-1), refined
    with a 2D quadratic fit over the 3x3 neighbourhood of the extremal node."""
    j, i = np.unravel_index(np.argmax(sign * psi), psi.shape)
    if 0 < i < len(xf) - 1 and 0 < j < len(yf) - 1:
        X, Y = np.meshgrid(xf[i - 1:i + 2], yf[j - 1:j + 2])
        Z = psi[j - 1:j + 2, i - 1:i + 2]
        A = np.column_stack([np.ones(9), X.ravel(), Y.ravel(), X.ravel() ** 2,
                             X.ravel() * Y.ravel(), Y.ravel() ** 2])
        c = np.linalg.lstsq(A, Z.ravel(), rcond=None)[0]
        H = np.array([[2 * c[3], c[4]], [c[4], 2 * c[5]]])
        try:
            x0, y0 = np.linalg.solve(H, -c[1:3])
            if xf[i - 1] <= x0 <= xf[i + 1] and yf[j - 1] <= y0 <= yf[j + 1]:
                val = c @ [1, x0, y0, x0 ** 2, x0 * y0, y0 ** 2]
                return float(val), float(x0), float(y0)
        except np.linalg.LinAlgError:
            pass
    return float(psi[j, i]), float(xf[i]), float(yf[j])
