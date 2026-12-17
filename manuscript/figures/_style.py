"""Shared style for the manuscript figures: double-column width 7.2 in, text 9/8/7 pt, open frame, fixed category colours."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WIDTH = 7.2
BLUE, ORANGE, AQUA, PURPLE = "#257de0", "#f47230", "#00a383", "#8e5cd9"
GREY = "#6B6B6B"
plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titleweight": "normal",
    "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False, "lines.linewidth": 1.4, "lines.markersize": 4,
    "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "dejavusans",
})

def letter(ax, s, dx=-0.16, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")
