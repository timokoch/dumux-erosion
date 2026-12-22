# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""SI Fig. S2: Minkowski functionals of one run of the regime diagram and the criterion for a stable pattern.

    python fig_stable_pattern.py OUT

(a) cell-averaged solid fraction at the end of the run with the level line; (b)-(e) area, boundary, counted
parts and counted holes of the region below the level; (f)-(i) the same four functionals against time, with the
window before the first checkpoint at which the pattern is stable.
"""

import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.patches import Rectangle

import regime as rg
from eikonal import minkowski as mk
from eikonal.plotting import PANEL_LABEL_SIZE, PAPER_STYLE
from regime import er, rd

plt.switch_backend("Agg")

CAPACITANCE, RATE = 1.0, 0.01
PART_COLORS = ("#5b1fa3", "#2f6db5", "#2a9d8f", "#7a9a2e", "#8c564b", "#c2549d")
AREA_COLOR, BOUNDARY_COLOR, HOLE_COLOR = "#8f7fd1", "#1f1f1f", "#f28e2b"
SHALLOW_COLOR, SET_COLOR, FRAME_COLOR = "#cfcfcf", "#e2e2e2", "0.5"


def framed(ax, shape):
    ax.add_patch(Rectangle((-0.5, -0.5), shape[1], shape[0], fill=False, ec=FRAME_COLOR, lw=0.5, clip_on=False))
    ax.set_axis_off()


def main():
    out = sys.argv[1]
    run = rg.RUNS / rd.tile_run(CAPACITANCE, RATE)
    window = mk.window(mk.record(run)["parameters"], rg.loading_time(CAPACITANCE, rg.intact_load()))
    times, table = mk.series(run)
    stop = mk.first_stable(times, table, window, rg.RAMP)
    if stop is None:
        raise SystemExit("the pattern is not stable at any checkpoint")
    window_start = times[min(int(np.argmin(np.abs(times - (times[stop] - window)))), stop - 1)]
    all_cells = mk.cell_averages(er.load(run)["phi"])
    cells_per_side = all_cells.shape[1]
    cells = all_cells[mk.MARGIN:-mk.MARGIN, mk.MARGIN:-mk.MARGIN]
    below = cells < mk.LEVEL
    parts = mk.label_parts(cells, mk.LEVEL, mk.DEPTH)
    holes = mk.label_holes(cells, mk.LEVEL, mk.DEPTH)
    print(f"t_* = {window:g}, stable from t = {times[stop]:g} (window from t = {window_start:g}), "
          f"end t = {times[-1]:g}: parts {parts.max()}, holes {holes.max()}")

    plt.rcParams.update(PAPER_STYLE)
    size, map_gap, bar, bar_gap = 1.18, 0.14, 0.07, 0.04
    graph_bottom, graph_height, row_gap, letter_space = 0.4, 0.78, 0.4, 0.2
    map_bottom = graph_bottom + graph_height + row_gap
    width, height = rg.SI_WIDTH_IN, map_bottom + size + letter_space
    fig = plt.figure(figsize=(width, height))

    def axes(left, low, wide, tall):
        return fig.add_axes([left / width, low / height, wide / width, tall / height])

    def letter(x, y, text):
        fig.text(x / width, y / height, text, fontsize=PANEL_LABEL_SIZE, va="bottom")

    left_a = 0.12
    field = axes(left_a, map_bottom, size, size)
    field.imshow(cells, origin="lower", cmap=rg.FIELD_CMAP, vmin=0.0, vmax=1.0, interpolation="none", rasterized=True)
    field.contour(cells, [mk.LEVEL], colors="white", linewidths=0.5)
    field.set_axis_off()
    cax = axes(left_a + size + bar_gap, map_bottom, bar, size)
    colorbar = fig.colorbar(ScalarMappable(Normalize(0.0, 1.0), rg.FIELD_CMAP), cax=cax, ticks=[0, mk.LEVEL, 1])
    colorbar.ax.set_yticklabels(["0", r"$\lambda$", "1"])
    colorbar.ax.axhline(mk.LEVEL, color="white", lw=0.8)
    colorbar.outline.set_visible(False)
    colorbar.ax.set_ylabel(r"$\bar\phi$", labelpad=1)

    lefts = [left_a + size + bar_gap + bar + 0.37 + k * (size + map_gap) for k in range(4)]
    area_map, boundary_map, parts_map, holes_map = (axes(x, map_bottom, size, size) for x in lefts)
    area_map.imshow(np.where(below, 1, 0), origin="lower", cmap=ListedColormap(["white", AREA_COLOR]),
                    vmin=0, vmax=1, interpolation="none", rasterized=True)
    boundary_map.contour(cells, [mk.LEVEL], colors=BOUNDARY_COLOR, linewidths=0.4)
    boundary_map.set_xlim(-0.5, cells.shape[1] - 0.5)
    boundary_map.set_ylim(-0.5, cells.shape[0] - 0.5)
    boundary_map.set_aspect("equal")
    colors = np.full(cells.shape, -1)
    colors[parts == 0] = 0
    for number in range(1, parts.max() + 1):
        colors[parts == number] = 1 + (number - 1) % len(PART_COLORS)
    parts_map.imshow(colors + 1, origin="lower", cmap=ListedColormap(["white", SHALLOW_COLOR, *PART_COLORS]),
                     vmin=-0.5, vmax=len(PART_COLORS) + 1.5, interpolation="none", rasterized=True)
    shading = np.where(below, 1, 0)
    shading[holes > 0] = 2
    holes_map.imshow(shading, origin="lower", cmap=ListedColormap(["white", SET_COLOR, HOLE_COLOR]), vmin=-0.5,
                     vmax=2.5, interpolation="none", rasterized=True)
    for ax in (area_map, boundary_map, parts_map, holes_map):
        framed(ax, cells.shape)

    graph_left, graph_width, graph_gap = 0.52, 1.2, 0.53
    scale = {"area": cells_per_side**2, "length": cells_per_side, "parts": 1, "holes": 1}
    graphs = [("area", AREA_COLOR, r"area $A_{0.6}/L^2$"), ("length", BOUNDARY_COLOR, r"boundary $P_{0.6}/L$"),
              ("parts", PART_COLORS[0], r"parts $N_p$"), ("holes", HOLE_COLOR, r"holes $N_h$")]
    graph_axes = []
    for k, (name, color, label) in enumerate(graphs):
        ax = axes(graph_left + k * (graph_width + graph_gap), graph_bottom, graph_width, graph_height)
        values = np.array([row[name] for row in table], dtype=float) / scale[name]
        if name in ("parts", "holes"):
            ax.step(times, values, where="post", color=color, lw=1.0)
            ax.set_ylim(0, values.max() + 2)
        else:
            ax.plot(times, values, color=color, lw=1.0)
            ax.set_ylim(0, 1.15 * values.max())
        ax.axvspan(window_start, times[stop], color="0.88", lw=0, zorder=0)
        ax.axvline(times[stop], color="0.3", lw=0.8)
        ax.set_xlim(0, times[-1])
        ax.set_ylabel(label, labelpad=1)
        ax.spines[["top", "right"]].set_visible(False)
        graph_axes.append(ax)
    first, last = graph_axes[0].get_position(), graph_axes[-1].get_position()
    fig.text((first.x0 + last.x1) / 2, 0.02 / height, r"time $k_b t$", ha="center", va="bottom")

    top = map_bottom + size + 0.03
    letter(left_a, top, "(a)")
    for text, x in zip("bcde", lefts):
        letter(x, top, f"({text})")
    for text, ax in zip("fghi", graph_axes):
        letter(ax.get_position().x0 * width - 0.45, graph_bottom + graph_height + 0.05, f"({text})")
    fig.savefig(out, dpi=600)


if __name__ == "__main__":
    main()
