from pathlib import Path

import matplotlib.pyplot as plt


PLOT_DPI = 300
FIGSIZE_STANDARD = (7.5, 5.8)
POINT_SIZE = 18
POINT_ALPHA_SIGNAL = 0.85
POINT_ALPHA_BACKGROUND = 0.45
LINE_WIDTH = 1.0
GRID_ALPHA = 0.15
TITLE_SIZE = 14
LABEL_SIZE = 12
TICK_SIZE = 10
LEGEND_SIZE = 11


def apply_plot_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "axes.unicode_minus": True,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "axes.titlesize": TITLE_SIZE,
        "axes.titlepad": 12,
        "axes.labelsize": LABEL_SIZE,
        "axes.labelpad": 8,
        "xtick.labelsize": TICK_SIZE,
        "ytick.labelsize": TICK_SIZE,
        "legend.fontsize": LEGEND_SIZE,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.16,
    })


def term_rows(labels, groups=None):
    """Return row centres and total height in inches, including wrapped lines."""
    centers = []
    height = 0.0
    for i, label in enumerate(labels):
        if groups is not None and i and groups[i] != groups[i - 1]:
            height += 0.25
        row_height = 0.38 + 0.20 * label.count("\n")
        centers.append(height + row_height / 2)
        height += row_height
    return centers, height


def save_ora(fig: plt.Figure, comp_dir: Path, kind: str) -> None:
    try:
        for suffix in ("png", "pdf"):
            fig.savefig(comp_dir / f"{comp_dir.name}_ref_{kind}.{suffix}", dpi=PLOT_DPI)
    finally:
        plt.close(fig)


def note_empty_ora(comp_dir: Path, kind: str, reason: str) -> None:
    note = comp_dir / f"{comp_dir.name}_ref_{kind}.empty.txt"
    note.write_text(f"No {kind.upper()} plot for {comp_dir.name}: {reason}.\n", encoding="utf-8")
