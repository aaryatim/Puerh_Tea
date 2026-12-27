"""Shared matplotlib style for the figure scripts."""
import re
from pathlib import Path

import matplotlib as mpl

DOUBLE_COL = 7.0    # inches

# Okabe-Ito
OKABE_ITO = {
    "orange": "#E69F00", "sky blue": "#56B4E9", "bluish green": "#009E73", "yellow": "#F0E442",
    "blue": "#0072B2", "vermillion": "#D55E00", "reddish purple": "#CC79A7", "black": "#000000",
}

# raw, ripe, then alphabetical
TEA_ORDER = ["Raw Puerh", "Ripe Puerh", "Black", "Green", "Oolong", "White"]
TEA_LABELS = {
    "Raw Puerh": "Raw pu-erh",
    "Ripe Puerh": "Ripe pu-erh",
    "Black": "Black",
    "Green": "Green",
    "Oolong": "Oolong",
    "White": "White",
}
TEA_COLORS = {
    "Raw Puerh": OKABE_ITO["vermillion"],
    "Ripe Puerh": OKABE_ITO["reddish purple"],
    "Black": OKABE_ITO["black"],
    "Green": OKABE_ITO["bluish green"],
    "Oolong": OKABE_ITO["sky blue"],
    "White": OKABE_ITO["yellow"],
}
OUTGROUP_COLOR = "#8E8E8E"   # anything not in TEA_COLORS

# same as the networks
POSITIVE_COLOR = "#FF7F00"
NEGATIVE_COLOR = "#1F78B4"

# importing seaborn.cm registers rocket
import seaborn.cm  # noqa: E402,F401
SEQUENTIAL_CMAP = "rocket"

TEXT_COLOR = "#222222"
MUTED_TEXT = "#666666"
EDGE_COLOR = "#333333"   # outline for light marks (yellow, sky blue) on white


def tea_group(tea_type):
    return {"Red": "Black", "Yan Cha": "Oolong"}.get(tea_type, tea_type)


def tea_color(tea_type):
    return TEA_COLORS.get(tea_group(tea_type), OUTGROUP_COLOR)


def round_half_up(x, ndigits):
    from decimal import Decimal, ROUND_HALF_UP
    return float(Decimal(str(x)).quantize(Decimal(1).scaleb(-ndigits), rounding=ROUND_HALF_UP))


def is_light(color):
    from matplotlib.colors import to_rgb
    lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in to_rgb(color)]
    lum = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]
    return 1.05 / (lum + 0.05) < 3


def apply_style(base_size=8):
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": base_size,
        "axes.titlesize": base_size,
        "axes.labelsize": base_size,
        "xtick.labelsize": base_size - 1,
        "ytick.labelsize": base_size - 1,
        "legend.fontsize": base_size - 1,
        "axes.linewidth": 0.6,
        "lines.linewidth": 0.75,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": TEXT_COLOR,
        "axes.labelcolor": TEXT_COLOR,
        "xtick.color": TEXT_COLOR,
        "ytick.color": TEXT_COLOR,
        "text.color": TEXT_COLOR,
        "legend.frameon": False,
        "axes.formatter.use_mathtext": True,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "figure.dpi": 150,
    })


def save_figure(fig, out_stem):
    out_stem = Path(out_stem)
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    kw = {"bbox_inches": "tight", "pad_inches": 0.02, "facecolor": "white"}
    written = []
    for fmt in ("svg", "png"):
        path = out_stem.with_suffix("." + fmt)
        fig.savefig(path, dpi=300 if fmt == "png" else None, **kw)
        if fmt == "svg":
            spell_out_svg_fonts(path)
        written.append(path)
    return written


# powerpoint ignores the css font shorthand matplotlib writes in svgs
_SVG_FONT_SHORTHAND = re.compile(r"font: ((?:(?:italic|oblique|small-caps|\d{3})\s+)*)([\d.]+px) ([^;\"]+)")


def spell_out_svg_fonts(path):
    path = Path(path)
    text = path.read_text(encoding="utf-8")

    def longhand(m):
        parts = []
        for token in m.group(1).split():
            if token in ("italic", "oblique"):
                parts.append(f"font-style: {token}")
            elif token == "small-caps":
                parts.append(f"font-variant: {token}")
            else:
                parts.append(f"font-weight: {token}")
        parts += [f"font-size: {m.group(2)}", f"font-family: {m.group(3).strip()}"]
        return "; ".join(parts)

    path.write_text(_SVG_FONT_SHORTHAND.sub(longhand, text), encoding="utf-8")
