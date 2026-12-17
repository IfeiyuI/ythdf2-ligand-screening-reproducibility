"""Plot comparative ligand PC densities and population-derived landscapes."""
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter

try:
    from audit_panel_alignment import require_matplotlib_panel_alignment
except ImportError:
    def require_matplotlib_panel_alignment(*args, **kwargs):
        return None

ROOT = Path(__file__).parent
COLORS = ("#356b9b", "#c14c29", "#28806b")
AB = "DF2_RNA__RA06044"
OTHER = "DF2_RNA__RA16320"
TEMPERATURE = 298
RT = 0.008314462618 * TEMPERATURE
BINS = 40


def load():
    groups = {}
    with (ROOT / "aligned_coordinates.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        next(reader)
        for row in reader:
            if row[0].startswith("#mapping"):
                left, right = [list(map(int, x.split(","))) for x in ",".join(row).split()[1:]]
                continue
            name, time, inside, distance, contacts, coords = row
            xyz = np.fromstring(coords, sep=" ")
            groups.setdefault(name, []).append((float(time), int(inside), float(distance), int(contacts), xyz))
    for rows in groups.values():
        np.testing.assert_allclose([r[0] for r in rows], np.arange(10001)/100)
    assert len(left) == len(right) == 20
    return groups, left, right


def calculate(name, keys, atom_indices, labels, groups):
    features = [np.stack([r[-1] for r in groups[k]]).reshape(10001, -1, 3)[:, idx, :].reshape(10001, -1)
                for k, idx in zip(keys, atom_indices)]
    masks = [np.array([bool(r[1]) for r in groups[k]]) for k in keys]
    bound = [x[m] for x, m in zip(features, masks)]
    weights = np.concatenate([np.full(len(x), 1 / (len(bound) * len(x))) for x in bound])
    pooled = np.concatenate(bound, axis=0)
    center = np.average(pooled, weights=weights, axis=0)
    _, s, axes = np.linalg.svd((pooled - center) * np.sqrt(weights[:, None]), full_matrices=False)
    variance = (100 * s[:2] ** 2 / np.sum(s ** 2)).tolist()
    scores = [(x - center) @ axes[:2].T for x in features]
    fit_scores = np.concatenate([xy[m] for xy, m in zip(scores, masks)])
    lo, hi = fit_scores.min(axis=0), fit_scores.max(axis=0)
    margin = .04 * (hi - lo)
    edges = [np.linspace(a, b, BINS + 1) for a, b in zip(lo-margin, hi+margin)]
    grids, energies, summary = [], [], []
    with (ROOT / f"{name}_projections.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["system", "time_ns", "in_pocket", "pocket_min_A", "contacts", "PC1_A", "PC2_A"])
        for label, key, xy, mask in zip(labels, keys, scores, masks):
            writer.writerows((key, *row[:4], *point) for row, point in zip(groups[key], xy))
            counts, _, _ = np.histogram2d(*xy[mask].T, bins=edges)
            assert counts.sum() == mask.sum()
            smooth = gaussian_filter(counts, 1, mode="constant")
            valid = (smooth >= .5) & (gaussian_filter((counts > 0).astype(float), 1) >= .15)
            density = np.ma.masked_where(~valid, smooth / smooth.sum())
            energy = -RT * np.ma.log(density / density.max())
            grids.append(density)
            energies.append(energy)
            probability = counts / counts.sum()
            midpoint = len(mask)//2
            split = [np.histogram2d(*sample[keep].T, bins=edges)[0]
                     for sample, keep in [(xy[:midpoint], mask[:midpoint]), (xy[midpoint:], mask[midpoint:])]]
            first, second = [part / part.sum() if part.sum() else None for part in split]
            overlap = float(np.minimum(first, second).sum()) if first is not None and second is not None else None
            mode = np.unravel_index(probability.argmax(), counts.shape)
            pcs = np.array([(edge[i] + edge[i+1])/2 for edge, i in zip(edges, mode)])
            frames = np.flatnonzero(mask)
            representative = int(frames[np.argmin(np.sum((xy[mask]-pcs)**2, axis=1))])
            summary.append(dict(system=label, frames=int(mask.sum()), total=len(mask),
                                first_half=int(mask[:midpoint].sum()), second_half=int(mask[midpoint:].sum()),
                                half_histogram_overlap=overlap, modal_frame_ns=groups[key][representative][0]))
    (ROOT / f"{name}_summary.json").write_text(json.dumps(
        dict(variance_percent=variance, systems=summary, center_A=center.tolist(),
             loadings=axes[:2].tolist(), temperature_K=TEMPERATURE, grid_bins=BINS,
             score_edges_A=[edge.tolist() for edge in edges],
             atom_indices_zero_based=[list(x) for x in atom_indices]), indent=2))
    return edges, grids, energies, variance, summary


def plot(name, labels, colors, data):
    edges, grids, energies, variance, summary = data
    plt.rcParams.update({"font.family":"Arial", "font.size":9, "pdf.fonttype":42,
                         "svg.fonttype":"none", "axes.spines.top":False, "axes.spines.right":False})
    fig = plt.figure(figsize=(7.1, 5.2))
    layout = fig.add_gridspec(2, len(labels), left=.115, right=.825, bottom=.125, top=.87,
                              height_ratios=[1,1],
                              hspace=.42, wspace=.28)
    vmax = max(float(g.max()) for g in grids) * 100
    fmax = np.ceil(max(float(g.max()) for g in energies))
    for col, (label, color, density, energy, info) in enumerate(zip(labels, colors, grids, energies, summary)):
        upper = fig.add_subplot(layout[0,col])
        lower = fig.add_subplot(layout[1,col], sharex=upper, sharey=upper)
        upper.set_title(f"{label}\n{info['frames']:,} / {info['total']:,} in pocket", fontsize=9, pad=5)
        dp = upper.pcolormesh(*edges, density.T*100, cmap="Blues", vmin=0, vmax=vmax, shading="flat")
        ep = lower.pcolormesh(*edges, energy.T, cmap="viridis_r", vmin=0, vmax=fmax, shading="flat")
        upper.spines["bottom"].set_color(color)
        lower.spines["bottom"].set_color(color)
        for ax in (upper, lower):
            ax.locator_params(nbins=4)
            ax.tick_params(length=2.5)
            if col:
                ax.tick_params(labelleft=False)
        upper.tick_params(labelbottom=False)
    bar_density = fig.add_axes([.854, upper.get_position().y0, .016, upper.get_position().height],
                               label="<colorbar>")
    bar_energy = fig.add_axes([.854, lower.get_position().y0, .016, lower.get_position().height],
                              label="<colorbar>")
    fig.colorbar(dp, cax=bar_density, label="Probability per bin (%)")
    fig.colorbar(ep, cax=bar_energy, label="Relative FEL (kJ/mol)")
    fig.supylabel(f"PC2 (Å, {variance[1]:.1f}%)", x=.026, fontsize=10)
    fig.supxlabel(f"PC1 (Å, {variance[0]:.1f}%)", y=.047, fontsize=10)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig, json_out=ROOT/f"{name}_alignment.json")
    fig.savefig(ROOT/f"{name}.png", dpi=300)
    fig.savefig(ROOT/f"{name}.pdf")
    fig.savefig(ROOT/f"{name}.svg")
    plt.close(fig)


if __name__ == "__main__":
    groups, left, right = load()
    family_keys = ["DF1_RNA__RA06044", AB, "DF3_RNA__RA06044"]
    family_labels = ["DF1", "DF2", "DF3"]
    pair_labels = ["RA06044", "RA16320"]
    for name, keys, indices, labels, colors in [
        ("RA06044_three_families", family_keys, [range(22)]*3, family_labels, COLORS),
        ("DF2_two_ligands", [AB, OTHER], [left,right], pair_labels, COLORS[:2]),
    ]:
        plot(name, labels, colors, calculate(name, keys, indices, labels, groups))



