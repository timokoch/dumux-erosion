# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""Main text Fig. 2: regime diagram with the load factor of all its runs beside their rows.

    python fig_regime_map.py OUT [--readme]

(A) solid fraction at the end of each run, rows by capacitance number and columns by microstructure evolution
number, each tile with the marker of its run in (B); (B) on top the imposed flow rate q_in(t) = Q min{1, t/T}, below
it, beside each row, the load factor of its runs against time in units of the ramp duration T, darker for faster
microstructure evolution and dashed for the static threshold, with the marker of each tile joined to the end of its
curve by a thin leader line and the loading time t_L of the row as a dashed vertical line.

With ``--readme``, (A) alone without markers and with the threshold written as in the README of the repository.
"""

import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patheffects import withStroke
from matplotlib.ticker import NullLocator

import regime as rg
from eikonal.plotting import PANEL_LABEL_SIZE, PAPER_STYLE, TEXT_WIDTH_IN
from regime import er, rd

plt.switch_backend("Agg")

MARKERS = {100.0: "o", 1.0: "s", 0.1: "^", 0.01: "D", 0.0: "v"}
SHADES = {100.0: 1.0, 1.0: 0.75, 0.1: 0.55, 0.01: 0.38, 0.0: 1.0}
"""Share of the curve colour, mixed with white, in the curve and marker of each microstructure evolution number."""
CURVE_COLOUR = "#2166ac"
STATIC_DASHES = (0, (3.0, 1.6))
LAST = rd.CAPACITANCES[-1]
CORNER_NAMES = {(0.0, 100.0): "erosion", (0.0, 0.0): "eikonal", (LAST, 0.0): "dielectric\nbreakdown",
                (LAST, 100.0): "fingering"}
THRESHOLD_GROUPS = [(0, 3, r"$\Gamma=\Gamma(g(\mathbf{x},t))$"), (4, 4, r"$\Gamma=\Gamma(g(\mathbf{x},0))$")]
"""First and last column of each group of the grid, and the threshold of its runs."""
README_THRESHOLD_GROUPS = [(0, 3, r"$\psi=\psi(g(\mathbf{x},t))$"), (4, 4, r"$\psi=\psi(g(\mathbf{x},0))$")]
README_MARGIN, README_DPI = 0.08, 180
TIME_LIMITS = (0.01, 3e5)
DECADES = [0.01, 0.1, 1.0, 10.0, 100.0, 1e3, 1e4]
LABELLED = {0.01: r"$10^{-2}$", 1.0: r"$1$", 100.0: r"$10^{2}$", 1e4: r"$10^{4}$"}
CHI_LIMITS = (0.2, 20.0)
LOADING_STYLE = dict(color="0.35", lw=0.7, ls=(0, (2.5, 1.5)), zorder=2, ymax=0.78)
"""Line of the loading time, ending below the capacitance written in the panel."""
PANEL_WIDTH = 1.5
"""Width of the panels of (B) in tile widths."""
MARKER_SIZE = 4.5
MARKER_STEP, MARKER_SPACING = 0.09, 0.085
"""In inches: distance from the end of a curve to its marker and smallest distance between two markers."""


def bold_ratio(numerator, denominator):
    return rf"\mathbfit{{k}}_{{\mathbfit{{{numerator}}}}}\mathbf{{/}}\mathbfit{{k}}_{{\mathbfit{{{denominator}}}}}"


AXIS_STYLE = dict(fontweight="bold", fontsize=9.0)
COLUMN_LABEL = rf"microstructure evolution ${bold_ratio('g', 'b')}$"
ROW_LABEL = rf"capacitance ${bold_ratio('b', 'r')}$"


def ratio_label(value):
    if value == 0:
        return "0"
    exponent = int(np.floor(np.log10(value)))
    if exponent <= 1:
        return f"{value:g}"
    return rf"${value / 10**exponent:g}\times10^{{{exponent}}}$"


def axes(fig, left, bottom, width, height):
    w, h = fig.get_size_inches()
    return fig.add_axes((left / w, bottom / h, width / w, height / h))


def letter(fig, x, y, text):
    w, h = fig.get_size_inches()
    fig.text(x / w, y / h, text, fontsize=PANEL_LABEL_SIZE, fontweight="bold", ha="left", va="baseline")


def curve_colour(rate):
    share = SHADES[rate]
    return tuple(share * np.array(to_rgb(CURVE_COLOUR)) + (1 - share) * np.ones(3))


def map_tiles(fig, left, top, size, gap, markers=True):
    """Tiles of the end states, without frames, each with the marker of its run in the lower left corner."""
    w, h = fig.get_size_inches()
    inset = 0.09
    for i, capacitance in enumerate(rd.CAPACITANCES):
        for j, rate in enumerate(rd.RATES):
            ax = axes(fig, left + j * (size + gap), top - (i + 1) * size - i * gap, size, size)
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)
            ax.imshow(er.load(rg.RUNS / rd.tile_run(capacitance, rate))["phi"], origin="lower", cmap=rg.FIELD_CMAP,
                      vmin=0.0, vmax=1.0, interpolation="none", rasterized=True)
            if markers:
                ax.plot([inset / size], [inset / size], transform=ax.transAxes, ls="none", marker=MARKERS[rate],
                        ms=5.0, mfc=curve_colour(rate), mec="0.15", mew=0.6, clip_on=False, zorder=4)
            name = CORNER_NAMES.get((capacitance, rate))
            if name is not None:
                ax.text(0.96, 0.04, name, transform=ax.transAxes, ha="right", va="bottom", multialignment="right",
                        fontweight="bold", linespacing=0.95, path_effects=[withStroke(linewidth=2.0, foreground="w")])
            if i == 0:
                ax.set_title(f"{rate:g}", pad=2.5)
            if j == 0:
                ax.set_ylabel(ratio_label(rg.rate_ratio(capacitance)), labelpad=2.5)
    width = len(rd.RATES) * size + (len(rd.RATES) - 1) * gap
    height = len(rd.CAPACITANCES) * size + (len(rd.CAPACITANCES) - 1) * gap
    fig.text((left + 0.5 * width) / w, (top + 0.47) / h, COLUMN_LABEL, ha="center", va="baseline", **AXIS_STYLE)
    fig.text((left - 0.46) / w, (top - 0.5 * height) / h, ROW_LABEL, ha="center", va="center", rotation=90,
             **AXIS_STYLE)
    return width


def threshold_groups(fig, left, top, size, gap, rise, groups=THRESHOLD_GROUPS):
    """A bracket over each group of columns, ``rise`` inches above the grid, with the threshold of its runs."""
    w, h = fig.get_size_inches()
    inset, tick = 0.03, 0.035
    for first, last, label in groups:
        start = left + first * (size + gap) + inset
        stop = left + last * (size + gap) + size - inset
        fig.add_artist(Line2D([start / w, start / w, stop / w, stop / w],
                              [(top + rise - tick) / h, (top + rise) / h, (top + rise) / h, (top + rise - tick) / h],
                              color="0.35", lw=0.6))
        fig.text(0.5 * (start + stop) / w, (top + rise + 0.045) / h, label, ha="center", va="baseline")


def solidity_key(fig, start, stop, middle):
    """Slim horizontal key of the solid fraction on one line from ``start`` to ``stop``: label, 0, bar, 1."""
    bar_height, pad = 0.06, 0.04
    w, h = fig.get_size_inches()
    label = fig.text(start / w, middle / h, r"solid fraction $\phi$", ha="left", va="center")
    one = fig.text(stop / w, middle / h, "1", ha="right", va="center")
    fig.canvas.draw()
    label_end = label.get_window_extent().x1 / fig.dpi
    one_start = one.get_window_extent().x0 / fig.dpi
    zero = fig.text((label_end + 0.08) / w, middle / h, "0", ha="left", va="center")
    fig.canvas.draw()
    left = zero.get_window_extent().x1 / fig.dpi + pad
    cax = axes(fig, left, middle - 0.5 * bar_height, one_start - pad - left, bar_height)
    bar = fig.colorbar(ScalarMappable(cmap=rg.FIELD_CMAP, norm=Normalize(0.0, 1.0)), cax=cax, orientation="horizontal")
    bar.outline.set_linewidth(0.5)
    bar.set_ticks([])


def marker_places(ends):
    """Places of the markers in inches, in one column MARKER_STEP to the right of the last end of a curve. Markers that
    would overlap are spread vertically around the mean of their ends, keeping the order of the ends."""
    places = np.array([[x + MARKER_STEP, y] for x, y in ends])
    places[:, 0] = places[:, 0].max()
    order = list(np.argsort(places[:, 1], kind="stable"))
    gaps = [np.sqrt(max(MARKER_SPACING**2 - (places[b, 0] - places[a, 0])**2, 0.0)) for a, b in zip(order, order[1:])]
    groups = [[k] for k in range(len(order))]
    while True:
        lows = []
        for group in groups:
            offsets = np.concatenate([[0.0], np.cumsum([gaps[k] for k in group[:-1]])])
            lows.append(np.mean([places[order[k], 1] for k in group] - offsets))
        merged = False
        for g in range(len(groups) - 1):
            top = lows[g] + sum(gaps[k] for k in groups[g][:-1])
            if lows[g + 1] - top < gaps[groups[g][-1]] - 1e-9:
                groups[g:g + 2] = [groups[g] + groups[g + 1]]
                merged = True
                break
        if not merged:
            break
    result = places.copy()
    for group, low in zip(groups, lows):
        y = low
        for n, k in enumerate(group):
            result[order[k], 1] = y
            if n < len(group) - 1:
                y += gaps[k]
    return result


def end_markers(ax, ends):
    """The marker of each run beside the end of its curve, joined to it by a thin leader line."""
    fig = ax.figure
    box = ax.get_window_extent()
    origin = np.array([box.x0, box.y0])
    inches = (ax.transData.transform([[x, y] for _, x, y in ends]) - origin) / fig.dpi
    places = ax.transData.inverted().transform(marker_places(inches) * fig.dpi + origin)
    for (rate, x, y), (tx, ty) in zip(ends, places):
        ax.plot([x, tx], [y, ty], color="0.15", lw=0.4, zorder=5, solid_capstyle="butt", clip_on=False)
        ax.plot([tx], [ty], ls="none", marker=MARKERS[rate], ms=MARKER_SIZE, mfc=curve_colour(rate), mec="0.15",
                mew=0.6, zorder=6, clip_on=False)


def time_axis(ax):
    ax.set_xscale("log")
    ax.set_xlim(*TIME_LIMITS)
    ax.xaxis.tick_top()
    ax.xaxis.set_label_position("top")
    ax.set_xticks(DECADES, [LABELLED.get(t, "") for t in DECADES])
    ax.xaxis.set_minor_locator(NullLocator())


def forcing_strip(ax):
    time = np.geomspace(*TIME_LIMITS, 400)
    flow = np.minimum(time, 1.0)
    ax.fill_between(time, 0.0, flow, color="0.88", lw=0.0, zorder=2)
    ax.plot(time, flow, color="0.25", lw=1.0, zorder=3)
    time_axis(ax)
    ax.set_ylim(0.0, 1.15)
    ax.yaxis.tick_right()
    ax.set_yticks([0.0, 1.0], ["0", r"$Q$"])
    ax.text(0.96, 0.42, r"$q_{in}(t)$", transform=ax.transAxes, ha="right", va="center")
    for spine in ("bottom", "left"):
        ax.spines[spine].set_visible(False)


def row_panel(ax, row, load):
    capacitance = rd.CAPACITANCES[row]
    t_load = rg.loading_time(capacitance, load)
    ax.axhline(1.0, color="0.75", lw=0.6, zorder=1)
    ax.axvline(t_load / rg.RAMP, **LOADING_STYLE)
    ax.text(1.18 * t_load / rg.RAMP, 0.26, r"$t_L$", color=LOADING_STYLE["color"], ha="left", va="center")
    ends = []
    for rate in sorted(rd.RATES, key=lambda rate: (rate == 0, SHADES[rate])):
        time, load_factor = rg.load_factor(capacitance, rate)
        shown = (time > 0) & (time / rg.RAMP <= TIME_LIMITS[1])
        x, y = time[shown] / rg.RAMP, load_factor[shown]
        ax.plot(x, y, color=curve_colour(rate), lw=1.1, ls=STATIC_DASHES if rate == 0 else "-",
                zorder=3 + SHADES[rate])
        ends.append((rate, x[-1], y[-1]))
    time_axis(ax)
    ax.set_yscale("log")
    ax.set_ylim(*CHI_LIMITS)
    end_markers(ax, ends)
    ax.text(0.97, 0.97, rf"$k_b/k_r={ratio_label(rg.rate_ratio(capacitance)).strip('$')}$", transform=ax.transAxes,
            ha="right", va="top", zorder=6)
    ax.tick_params(labeltop=False)
    ax.yaxis.tick_right()
    ax.yaxis.set_label_position("right")
    ax.set_yticks([1.0], ["1"])
    ax.set_yticks([0.3, 3.0], ["0.3", "3"], minor=True)
    ax.tick_params(axis="y", which="minor", labelsize=plt.rcParams["ytick.labelsize"])
    for spine in ("bottom", "left"):
        ax.spines[spine].set_visible(False)


def build(out_path, readme=False):
    gap, panel_gap, left, right_of_panels = 0.035, 0.12, 0.62, 0.40
    columns, rows = len(rd.RATES), len(rd.CAPACITANCES)
    size = (TEXT_WIDTH_IN - left - (columns - 1) * gap - panel_gap - right_of_panels) / (columns + PANEL_WIDTH)
    panel_width = PANEL_WIDTH * size
    top_margin, bottom_margin = 0.66 if readme else 0.88, 0.17
    strip, strip_gap, letter_rise = 0.26, 0.07, 0.72
    height = rows * size + (rows - 1) * gap + top_margin + bottom_margin
    top = height - top_margin
    if readme:
        with plt.rc_context(PAPER_STYLE):
            fig = plt.figure(figsize=(left + columns * size + (columns - 1) * gap + README_MARGIN, height))
            grid_width = map_tiles(fig, left, top, size, gap, markers=False)
            threshold_groups(fig, left, top, size, gap, 0.20, README_THRESHOLD_GROUPS)
            solidity_key(fig, left, left + grid_width, 0.07)
            fig.savefig(out_path, dpi=README_DPI)
        plt.close(fig)
        return
    load = rg.intact_load()
    with plt.rc_context(PAPER_STYLE):
        fig = plt.figure(figsize=(TEXT_WIDTH_IN, height))
        grid_width = map_tiles(fig, left, top, size, gap)
        threshold_groups(fig, left, top, size, gap, 0.20)
        fig.canvas.draw()
        row_label = next(text for text in fig.texts if text.get_text() == ROW_LABEL)
        # the box of the rotated label includes the descent of the font, which its glyphs do not reach
        letter(fig, row_label.get_window_extent().x0 / fig.dpi + 0.024, top + letter_rise, "A")
        right = left + grid_width + panel_gap
        flow = axes(fig, right, top + strip_gap, panel_width, strip)
        forcing_strip(flow)
        flow.set_xlabel(r"time $t/T$", labelpad=2.0)
        for row in range(rows):
            ax = axes(fig, right, top - (row + 1) * size - row * gap, panel_width, size)
            row_panel(ax, row, load)
            if row == rows // 2 - 1:
                ax.set_ylabel(r"load factor $\chi=\Delta P/W[g(t)]$", labelpad=3.0)
                ax.yaxis.set_label_coords(1.0 + 0.27 / panel_width, -0.5 * gap / size)
        letter(fig, right, top + letter_rise, "B")
        solidity_key(fig, left, left + grid_width, 0.07)
        fig.savefig(out_path, dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    build(sys.argv[1], readme="--readme" in sys.argv[2:])
