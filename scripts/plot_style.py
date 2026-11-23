"""
plot_style.py - shared publication style for ProxiPDB figures.

Keep this file in the repo's  scripts/  directory. Import it once at the top of
every analysis notebook (the import cell handles the scripts/ path):

    import os, sys
    for _cand in ("scripts", os.path.join("..", "scripts")):
        if os.path.isdir(_cand):
            sys.path.insert(0, os.path.abspath(_cand)); break
    from plot_style import apply_style, PROXI_COLORS, MODALITY_COLORS, cm, save_fig
    apply_style()

Design targets: Journal of Cheminformatics / BMC. Single-column width 85 mm,
double-column 170 mm. Body font 8 pt, panel labels 10 pt bold. Vector output
(PDF/SVG) with fonttype 42 so fonts stay editable and are not converted to
Type 3 (which some journals reject).

Nothing here is destructive: apply_style() only sets matplotlib rcParams and can
be called repeatedly.
"""

from __future__ import annotations
import matplotlib as mpl
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# Physical sizing helpers (journals specify widths in mm)
# ---------------------------------------------------------------------------
MM = 1.0 / 25.4  # 1 mm in inches

SINGLE_COL_MM = 85.0     # JCheminform single column
DOUBLE_COL_MM = 170.0    # JCheminform double column (full width)
MAX_HEIGHT_MM = 225.0    # keep figures within one page height


def cm(width_mm: float, height_mm: float) -> tuple[float, float]:
    """Return a matplotlib figsize (inches) from millimetre dimensions."""
    return (width_mm * MM, height_mm * MM)


# Convenience presets
FIG_SINGLE = cm(SINGLE_COL_MM, 70)     # typical single-column panel
FIG_DOUBLE = cm(DOUBLE_COL_MM, 90)     # typical double-column multi-panel row


# ---------------------------------------------------------------------------
# Colour palette
# ---------------------------------------------------------------------------
# A restrained, colour-blind-safe palette (Okabe-Ito derived). Use these named
# entries rather than raw hex in notebooks so all figures stay consistent.
PROXI_COLORS = {
    "blue":      "#0072B2",
    "orange":    "#E69F00",
    "green":     "#009E73",
    "vermilion": "#D55E00",
    "purple":    "#CC79A7",
    "skyblue":   "#56B4E9",
    "yellow":    "#F0E442",
    "grey":      "#7F7F7F",
    "darkviolet":"#5D2E8C",  # mechanism-classification "direct contact" base
    "ink":       "#222222",  # near-black for text/axes
    "light":     "#E6E6E6",  # light fill / gridlines
}

# Fixed modality colours - use the SAME colour for a modality in every figure.
MODALITY_COLORS = {
    "Molecular Glue": PROXI_COLORS["blue"],
    "PROTAC":         PROXI_COLORS["orange"],
    "Molecular Hook": PROXI_COLORS["green"],
    "glue":           PROXI_COLORS["blue"],
    "protac":         PROXI_COLORS["orange"],
    "hook":           PROXI_COLORS["green"],
}

def _lighten(hex_color: str, amount: float = 0.55) -> str:
    """Blend a hex colour toward white by `amount` (0 = unchanged, 1 = white).

    Used to derive a lighter "second shade" of a colour (e.g. for a P1-vs-P2
    or UPS-vs-target sub-series within one modality) directly from the base
    colour, so the light variant can never drift out of sync with it.
    """
    hex_color = hex_color.lstrip("#")
    r, g, b = (int(hex_color[i:i + 2], 16) for i in (0, 2, 4))
    r = round(r + (255 - r) * amount)
    g = round(g + (255 - g) * amount)
    b = round(b + (255 - b) * amount)
    return f"#{r:02x}{g:02x}{b:02x}"

# Lighter tint of each modality colour, for charts that need a second "shade"
# within one modality (e.g. P1 vs P2, or UPS-protein vs target sub-series).
# Derived from MODALITY_COLORS itself so the two always stay in sync.
MODALITY_COLORS_LIGHT = {k: _lighten(v) for k, v in MODALITY_COLORS.items()}

# Experimental-method palette (unrelated to modality). Matches Fig 2 panel A;
# "Other" is a catch-all some notebooks fold NMR into, so it stays distinct
# from the dedicated "NMR" entry rather than assuming callers always split
# out all three methods.
METHOD_COLORS = {
    "X-ray":   PROXI_COLORS["purple"],
    "Cryo-EM": PROXI_COLORS["yellow"],
    "NMR":     PROXI_COLORS["skyblue"],
    "Other":   PROXI_COLORS["grey"],
}

def modality_key(label: str) -> str:
    """Map a display label ('Molecular Glues', 'PROTACs', ...) to its
    MODALITY_COLORS / MODALITY_COLORS_LIGHT key ('Molecular Glue', 'PROTAC', ...)."""
    return label.rstrip("s") if label not in MODALITY_COLORS else label

def style_fig(fig, height=None):
    """Apply consistent typography/background styling to any Plotly figure.
    Safe to call on every chart in a notebook -- only touches layout, never
    a chart's data or its existing colour choices."""
    fig.update_layout(
        template="plotly_white",
        font=dict(family="Arial, Helvetica, sans-serif", size=13),
        title_font=dict(size=16),
        legend_title_font=dict(size=12),
        margin=dict(t=70, l=60, r=30, b=60),
    )
    if height:
        fig.update_layout(height=height)
    return fig

# Mechanism-call colours (PISA), kept modality-neutral per the label change.
# "direct contact" and "weak/ambiguous contact" deliberately share ONE base
# colour (darkviolet) and are distinguished only by alpha (see
# MECHANISM_ALPHA below) -- the same solid-vs-lighter convention Fig 3 panel B
# uses for its stacked bars. This is deliberate: the two calls differ only by
# where a tunable area/p-value cutoff falls, not by a qualitatively different
# kind of contact, so two unrelated hues would overstate how categorical that
# distinction is. "no contact" and "no PISA data" are genuinely different
# situations (no interface at all / no data), so they keep distinct colours.
MECHANISM_COLORS = {
    "direct contact":         PROXI_COLORS["darkviolet"],
    "weak/ambiguous contact": PROXI_COLORS["darkviolet"],
    "no contact":             PROXI_COLORS["vermilion"],
    "no PISA data":           PROXI_COLORS["light"],
}

# Per-key alpha to pair with MECHANISM_COLORS. Apply via
# matplotlib.colors.to_rgba(MECHANISM_COLORS[k], alpha=MECHANISM_ALPHA[k])
# wherever a wedge/bar facecolor is set, so "weak/ambiguous contact" always
# renders as a visibly lighter tint of the same "direct contact" colour.
MECHANISM_ALPHA = {
    "direct contact":         1.0,
    "weak/ambiguous contact": 0.45,
    "no contact":             1.0,
    "no PISA data":           1.0,
}


# ---------------------------------------------------------------------------
# The rcParams block
# ---------------------------------------------------------------------------
def apply_style() -> None:
    """Apply the ProxiPDB publication rcParams. Safe to call repeatedly.

    seaborn is themed FIRST and our rcParams are applied on top. (Until v1.2.0 the
    order was reversed and sns.set_theme(..., rc=mpl.rcParams) was handed the live
    rcParams object, which seaborn rewrites before applying "rc": the paper context
    then won - fonts 9.6/8.8 pt instead of 8/7 pt, top/right spines back on, and
    seaborn's "deep" palette replacing the Okabe-Ito cycle.)
    """
    try:
        import seaborn as sns
        sns.set_theme(context="paper", style="ticks")
    except ImportError:
        pass
    mpl.rcParams.update({
        # --- fonts ---
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 9,
        "axes.titleweight": "bold",
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "legend.title_fontsize": 7,
        "figure.titlesize": 10,
        "figure.titleweight": "bold",

        # --- lines and ticks ---
        "axes.linewidth": 0.8,
        "grid.linewidth": 0.5,
        "lines.linewidth": 1.2,
        "lines.markersize": 4,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "xtick.minor.width": 0.6,
        "ytick.minor.width": 0.6,
        "xtick.direction": "out",
        "ytick.direction": "out",

        # --- axes appearance ---
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "axes.axisbelow": True,
        "axes.edgecolor": PROXI_COLORS["ink"],
        "axes.labelcolor": PROXI_COLORS["ink"],
        "text.color": PROXI_COLORS["ink"],
        "xtick.color": PROXI_COLORS["ink"],
        "ytick.color": PROXI_COLORS["ink"],

        # --- colour cycle ---
        "axes.prop_cycle": mpl.cycler(color=[
            PROXI_COLORS["blue"], PROXI_COLORS["orange"], PROXI_COLORS["green"],
            PROXI_COLORS["vermilion"], PROXI_COLORS["purple"],
            PROXI_COLORS["skyblue"], PROXI_COLORS["grey"],
        ]),

        # --- output ---
        "figure.dpi": 150,          # screen preview
        "savefig.dpi": 300,         # raster fallback
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
        "savefig.transparent": False,
        "pdf.fonttype": 42,         # keep text as text, not Type 3
        "ps.fonttype": 42,
        "svg.fonttype": "none",     # let the SVG use real text elements

        # --- layout ---
        "figure.constrained_layout.use": True,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })



def panel_label(ax, letter: str, dx: float = 0.0, dy: float = 0.7) -> None:
    """Place a bold panel label (A, B, C ...) just ABOVE the top-left corner.

    The label sits above the axes' top edge (not to its left), so it never
    collides with y-tick labels, y-axis labels or long horizontal category
    labels. dx/dy are offsets in font-size multiples from the top-left corner
    (0, 1); increase dy if a panel has a title that needs more clearance.
    """
    from matplotlib.transforms import ScaledTranslation
    fig = ax.figure
    fs = 10  # panel-label font size in points
    offset = ScaledTranslation(dx * fs / 72.0, dy * fs / 72.0, fig.dpi_scale_trans)
    ax.text(0.0, 1.0, letter,
            transform=ax.transAxes + offset,
            fontsize=fs, fontweight="bold", va="bottom", ha="left",
            color=PROXI_COLORS["ink"], clip_on=False)


def save_fig(fig, path_stem: str, formats=("pdf", "png"), dpi: int = 300) -> None:
    """Save a figure to multiple formats with one call.

    save_fig(fig, "../outputs/figures/fig3_mechanism")  ->  fig3_mechanism.pdf + .png
    Use pdf/svg for submission and revision; png only for quick preview or
    slide use. Convert the final pdf to 300/600 dpi TIFF at the very end if the
    journal insists (see the figures guide).
    """
    import os
    os.makedirs(os.path.dirname(path_stem) or ".", exist_ok=True)
    for fmt in formats:
        fig.savefig(f"{path_stem}.{fmt}", dpi=dpi, format=fmt)


if __name__ == "__main__":
    # Quick self-test: produce a swatch of the palette.
    apply_style()
    fig, ax = plt.subplots(figsize=cm(120, 40))
    for i, (name, hexv) in enumerate(PROXI_COLORS.items()):
        ax.bar(i, 1, color=hexv)
        ax.text(i, -0.12, name, rotation=45, ha="right", va="top", fontsize=7)
    ax.set_ylim(0, 1)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title("ProxiPDB palette")
    save_fig(fig, "../outputs/figures/_palette_check", formats=("png",))
    print("Wrote ../outputs/figures/_palette_check.png")
