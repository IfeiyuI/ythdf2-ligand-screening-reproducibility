from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.collections import PolyCollection
from matplotlib.patches import Polygon
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd



BLUE = "#6585BC"
TEAL = "#37808A"
CORAL = "#CF535E"
INK = "#263749"
GREY = "#A5B1BD"
PALE = "#D6E1EF"
STATES = ["DF1_RNA", "DF2_RNA", "DF2_ALT", "DF3_RNA", "DF3_ALT"]
STATE_LABELS = ["YTHDF1 RNA", "YTHDF2 RNA", "YTHDF2 alt.", "YTHDF3 RNA", "YTHDF3 alt."]
STATE_COLORS = ["#5A7BB3", "#327F87", "#73A9AA", "#C85D66", "#9B7198"]
RNA_STATES = ["DF1_RNA", "DF2_RNA", "DF3_RNA"]
RNA_LABELS = ["YTHDF1", "YTHDF2", "YTHDF3"]
RNA_COLORS = [TEAL, CORAL, "#7A5195"]

mpl.rcParams.update({
    "font.family": "Arial", "font.size": 10, "axes.labelsize": 11,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 8.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
    "axes.linewidth": 0.65, "xtick.major.size": 3, "ytick.major.size": 3,
    "pdf.fonttype": 42, "svg.fonttype": "none", "axes.unicode_minus": True,
    "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
})


def read_tsv(path, columns=None):
    return pd.read_csv(path, sep="\t", usecols=columns)


def source(frame, name):
    frame.to_csv(HERE / "data" / f"{name}.csv", index=False)


def layout(rows, cols, **kwargs):
    fig = plt.figure(figsize=(10.4, 5.45))
    params = dict(left=.082, right=.973, bottom=.12, top=.89, wspace=.35, hspace=.64)
    params.update(kwargs)
    return fig, fig.add_gridspec(rows, cols, **params)


def label(ax, letter):
    ax.set_gid(letter)
    return ax.text(-.105, 1.08, letter, transform=ax.transAxes, fontweight="bold",
                   fontsize=13, ha="left", va="baseline", clip_on=False)


def interval_summary(ax, values, position, color, *, horizontal=True):
    """Draw the 5th–95th range, IQR and median with aligned marks."""
    values = np.asarray(values, dtype=float)
    if not len(values) or not np.isfinite(values).all():
        raise ValueError("An interval summary requires finite observations")
    low, q1, median, q3, high = np.quantile(values, [.05, .25, .5, .75, .95])
    if horizontal:
        ax.plot([low, high], [position, position], color=GREY, lw=.9, zorder=1)
        ax.plot([q1, q3], [position, position], color=color, lw=3.6, zorder=2)
        ax.plot([median, median], [position-.11, position+.11], color=INK, lw=1.0, zorder=3)
    else:
        ax.plot([position, position], [low, high], color=GREY, lw=.9, zorder=1)
        ax.plot([position, position], [q1, q3], color=color, lw=3.6, zorder=2)
        ax.plot([position-.11, position+.11], [median, median], color=INK, lw=1.0, zorder=3)




base=Path(__file__).resolve().parents[1]
a6=pd.read_csv(base/'Screening/S5_A7_gate.csv')
rna_gn=pd.read_csv(base/'GNINA/S7_scores.csv')
rna_sel=pd.read_csv(base/'GNINA/S7_selection.csv')
raw_scores = ['CNNscore', 'CNNaffinity', 'Affinity', 'CNNvariance']
fig, grid = layout(2, 3, wspace=.41, hspace=.74, right=.977)
ax = fig.add_subplot(grid[0, 0])
label(ax, "a")
vals = a6.median_state_best
bins = np.arange(-12.0, -6.0, .15)
valid_medians = vals[vals.notna()]
assert len(valid_medians) == 24635
selected_medians = vals[a6.included_in_A7]
ax.hist(valid_medians, bins=bins, density=True, color=GREY, alpha=.72,
        edgecolor="white", linewidth=.25, label="All scored parents")
ax.hist(selected_medians, bins=bins, density=True, color=BLUE, alpha=.78,
        edgecolor="white", linewidth=.25, label="4,172 retained parents")
ax.axvline(-10, color=INK, linestyle="--", lw=1)
ax.set(xlabel="Median QVina score (kcal/mol)", ylabel="Density")
ax.yaxis.set_major_locator(MaxNLocator(4))
ax.legend(frameon=False, loc="upper right", fontsize=7.2)
for pos, letter, metric, desc in zip(
    [(0, 1), (0, 2), (1, 0), (1, 1)], "bcde", raw_scores,
    ["CNNscore", "CNNaffinity (pK)", "GNINA affinity (kcal/mol)", "CNNvariance"],
):
    ax = fig.add_subplot(grid[pos])
    label(ax, letter)
    values = [rna_gn.loc[rna_gn.receptor.eq(state), metric] for state in RNA_STATES]
    for position, (data, color) in enumerate(zip(values, RNA_COLORS)):
        interval_summary(ax, data, 2 - position, color)
    ax.set(yticks=[2, 1, 0], yticklabels=RNA_LABELS, xlabel=desc,
           ylim=(-.55, 2.55))
    for tick, color in zip(ax.get_yticklabels(), RNA_COLORS):
        tick.set_color(color)
    ax.tick_params(axis="y", length=0)
ax = fig.add_subplot(grid[1, 2])
label(ax, "f")
ret = rna_sel.groupby("receptor").CNN_best_pose_replaces_QV_rank1.agg(["sum", "size"]).reindex(RNA_STATES)
ax.set(yticks=[0, 1, 2], yticklabels=RNA_LABELS,
       xlim=(0, 43), ylim=(-.65, 2.65), xlabel="Rank-1 pose replacements (n/39)")
ax.xaxis.set_major_locator(MaxNLocator(4, integer=True))
ax.invert_yaxis()
for y, state in enumerate(RNA_STATES):
    ax.plot([0, ret.loc[state, "sum"]], [y, y], color=RNA_COLORS[y], lw=7, solid_capstyle="butt")
    ax.text(ret.loc[state, "sum"] + 1.5, y,
            f"{int(ret.loc[state, 'sum'])}/{int(ret.loc[state, 'size'])}",
            va="center", ha="left", fontsize=8.3)

for panel in fig.axes:
    for t in panel.texts:
        if t.get_text()==panel.get_gid():t.set_visible(False)
fig.savefig(Path(__file__).with_name('S7.png'),dpi=400,facecolor='white')
plt.close(fig)

