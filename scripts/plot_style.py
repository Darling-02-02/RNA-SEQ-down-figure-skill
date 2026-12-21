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
    plt.rcParams["font.family"] = "Arial"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["axes.titlesize"] = TITLE_SIZE
    plt.rcParams["axes.labelsize"] = LABEL_SIZE
    plt.rcParams["xtick.labelsize"] = TICK_SIZE
    plt.rcParams["ytick.labelsize"] = TICK_SIZE
    plt.rcParams["legend.fontsize"] = LEGEND_SIZE
