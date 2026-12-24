# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""SI Fig. S3: the row of the largest capacitance at every computed microstructure evolution number.

    python fig_bottom_row.py OUT

(a) solid fraction at the end of each run, k_g/k_b decreasing to the right as in the regime diagram; (b) number
of channels (phi < 0.5) crossing horizontal lines near the sink.
"""

import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.ticker import MultipleLocator

import regime as rg
from eikonal.plotting import PANEL_LABEL_SIZE, PAPER_STYLE
from regime import er, rd

plt.switch_backend("Agg")

CAPACITANCE = rd.CAPACITANCES[-1]
RATES = sorted(set(rd.RATES) | set(rd.BOTTOM_RATES), reverse=True)
COUNT_HEIGHTS = [0.8, 0.85, 0.9]
"""Heights of the counting lines above the source, as fractions of the domain height."""
COLOR = "#5b1fa3"


def run_dir(rate):
    if rate in rd.BOTTOM_RATES:
        return rg.RUNS / "bottom" / f"kg{rate:g}"
    # the map run, not the longer run some tiles show, so that the runs of the row end together
    return rg.RUNS / "tiles" / rd.tile_name(CAPACITANCE, rate)


def crossings(phi):
    """Number of channel intervals (phi < 0.5) along each counting line."""
    out = []
    for height in COUNT_HEIGHTS:
        line = (phi[int(round(height * (phi.shape[0] - 1)))] < 0.5).astype(int)
        out.append(int(np.sum(np.diff(np.concatenate([[0], line, [0]])) == 1)))
    return out


def rate_label(rate):
    if rate == 0:
        return "0"
    exponent = int(np.floor(np.log10(rate) + 1e-9))
    mantissa = round(rate / 10**exponent, 6)
    if exponent >= -2:
        return f"{rate:g}"
    return rf"$10^{{{exponent}}}$" if mantissa == 1 else rf"${mantissa:g}\times10^{{{exponent}}}$"


def main():
    out = sys.argv[1]
    k_r = 1.0 / rg.rate_ratio(CAPACITANCE)
    tiles = {}
    for rate in RATES:
        files, times = rg.outputs(run_dir(rate))
        tiles[rate] = er.read_vti(files[-1])["phi"]
        if not np.all(np.isfinite(tiles[rate])):
            raise RuntimeError(f"{files[-1]}: non-finite solid fraction")
        print(f"k_g/k_b = {rate:g}: t = {times[-1]:g}, k_r t = {times[-1] * k_r:.4f}, "
              f"channel area {np.mean(tiles[rate] < 0.5):.4f}, crossings {crossings(tiles[rate])}")

    plt.rcParams.update(PAPER_STYLE)
    width, n = rg.SI_WIDTH_IN, len(RATES)
    left, right, gap, bar, bar_gap = 0.42, 0.42, 0.04, 0.07, 0.08
    size = (width - left - right - (n - 1) * gap) / n
    graph_height, label_space, between = 0.55, 0.36, 0.12
    height = label_space + graph_height + between + size + 0.08
    fig = plt.figure(figsize=(width, height))
    centres = np.array([left + j * (size + gap) + size / 2 for j in range(n)])

    tile_bottom = label_space + graph_height + between
    for j, rate in enumerate(RATES):
        ax = fig.add_axes([(centres[j] - size / 2) / width, tile_bottom / height, size / width, size / height])
        ax.imshow(tiles[rate], origin="lower", cmap=rg.FIELD_CMAP, vmin=0.0, vmax=1.0, interpolation="none",
                  rasterized=True)
        ax.set_axis_off()
    cax = fig.add_axes([(centres[-1] + size / 2 + bar_gap) / width, tile_bottom / height, bar / width, size / height])
    colorbar = fig.colorbar(ScalarMappable(Normalize(0.0, 1.0), rg.FIELD_CMAP), cax=cax, ticks=[0, 1])
    colorbar.outline.set_visible(False)
    colorbar.ax.set_ylabel(r"$\phi$", labelpad=-2)

    graph = fig.add_axes([(centres[0] - size / 2) / width, label_space / height,
                          (centres[-1] - centres[0] + size) / width, graph_height / height])
    counts = np.array([crossings(tiles[rate]) for rate in RATES])
    graph.vlines(centres, counts.min(axis=1), counts.max(axis=1), color=COLOR, lw=1.0)
    graph.plot(centres, counts[:, 1], "o", color=COLOR, ms=3.5, zorder=3)
    graph.set_xlim(centres[0] - size / 2, centres[-1] + size / 2)
    graph.set_ylim(0, max(counts.max(), 1) * 1.1 + 0.5)
    graph.yaxis.set_major_locator(MultipleLocator(10))
    graph.set_xticks(centres, [rate_label(rate) for rate in RATES])
    graph.set_xlabel(r"microstructure evolution $k_g/k_b$", labelpad=2)
    graph.set_ylabel("channels", labelpad=2)
    graph.spines[["top", "right"]].set_visible(False)

    fig.text(0.02, (tile_bottom + size) / height, "(a)", fontsize=PANEL_LABEL_SIZE, va="top")
    fig.text(0.02, (label_space + graph_height) / height, "(b)", fontsize=PANEL_LABEL_SIZE, va="bottom")
    fig.savefig(out, dpi=600)


if __name__ == "__main__":
    main()
