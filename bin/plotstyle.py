"""Shared figure style: one palette for every figure in the pipeline (Okabe-Ito based, colour-blind safe)."""
import matplotlib as mpl

SOURCE_ORDER = ["human_clinical", "poultry", "cattle", "swine", "food", "environmental"]
SOURCE_COLORS = {"human_clinical": "#D55E00", "poultry": "#E69F00", "cattle": "#8B5A2B", "swine": "#CC79A7",
                 "food": "#009E73", "environmental": "#0072B2"}
SOURCE_LABELS = {"human_clinical": "Human clinical", "poultry": "Poultry", "cattle": "Cattle", "swine": "Swine",
                 "food": "Food (non-meat)", "environmental": "Environmental"}
CAT20 = ["#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f", "#edc948", "#b07aa1", "#ff9da7", "#9c755f",
         "#86bcb6", "#d4a6c8", "#a0cbe8", "#ffbe7d", "#8cd17d", "#f1ce63", "#499894", "#d37295", "#79706e"]
OTHER = "#d9d9d9"
TEXT, TEXT2 = "#191919", "#666666"


def apply_style():
    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10.5, "axes.titleweight": "bold",
        "axes.titlelocation": "left", "axes.labelcolor": TEXT2, "axes.edgecolor": "#bbbbbb",
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
        "xtick.color": TEXT2, "ytick.color": TEXT2, "legend.frameon": False,
        "figure.facecolor": "white", "savefig.bbox": "tight", "savefig.facecolor": "white", "savefig.dpi": 200,
    })


def category_colors(values, top=12, order=None):
    """Colour the `top` most frequent categories, everything else grey ('Other')."""
    import pandas as pd
    vc = pd.Series(values).value_counts()
    keep = list(order or vc.index[:top])
    return {k: CAT20[i % len(CAT20)] for i, k in enumerate(keep)}, keep


def panel_label(ax, letter):
    ax.text(-0.12, 1.06, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")
