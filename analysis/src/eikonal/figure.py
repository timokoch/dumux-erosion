# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Draw surface predictions, their ranking scores, and cardiac growth predictions."""

from __future__ import annotations

from pathlib import Path
from typing import Any, NamedTuple

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Colormap, LinearSegmentedColormap, Normalize, to_rgba
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.transforms import ScaledTranslation

from .arrays import FloatArray
from .mesh import SurfaceMesh
from .model import slowness, uniform_slowness
from .plotting import (PANEL_LABEL_SIZE, PAPER_STYLE, TEXT_SIZE, TEXT_WIDTH_IN, camera, flat_map,
                       surface3d, unwrap)
from .scenarios import (COST_INDEX, cap_vertices, channels, checkpoints, corridor, read_pair,
                        run_dirs)
from .summary import (CARDIAC_DT, CARDIAC_SNAPSHOTS, growth_table, regime_table,
                      snapshot_drainage)
from .thumbnails import shape_thumbnails

plt.switch_backend("Agg")

DISTANCE_CMAP = LinearSegmentedColormap.from_list(
    "eikonal_distance", ["#6fb0a9", "#bcdad6", "#f9fcfb"])
DRAINAGE_CMAP = LinearSegmentedColormap.from_list(
    "eikonal_drainage", ["#fcf9f4", "#eebc8e", "#d0803f"])
DRAINAGE_DECADES = (-3, -2)
"""Decades of the draining area, as a fraction of the surface area, at the ends of its scale."""
CHANNEL = to_rgba("#061d46")
"""Colour of the channels of the full numerical model."""
PLAIN, DISORDER = "#b8bfc4", "#2c7fb8"
REFRESHED, ONCE, ADJACENT = "#0f8b8d", "#25324a", "#9a6b2f"
RING: dict[str, Any] = dict(mec="k", mew=0.8)
"""Outline of the markers of the predictions re-solved at a later time."""
MARKER_SIZE = 4.6

PLAIN_LABEL = r"$\|\nabla S\|=1$"
DISORDER_LABEL = r"$\|\nabla S\|=\sqrt{\psi(g)}$"
PRECISION_LABEL = ("mean fraction of predicted area becoming a\n"
                   "channel ($\\phi<0.5$) in the erosion model")
REFERENCE_LABEL = "within 1 cell of the channels at $t$"
DISTANCE_LABEL = "normalized weighted distance (eikonal prediction)"
DRAINAGE_LABEL = "draining area / surface area, log scale (eikonal prediction)"

SURFACES = ["sphere", "torus", "cardiac", "undulate"]
"""Surfaces of the bar chart, ordered from disorder to geometry setting the pattern."""
SUMMARY_TOP = 20.0
CARDIAC_VIEW = (25.0, 0.0)


class Layout(NamedTuple):
    """Positions in inches from the lower left corner of the figure."""

    width: float = TEXT_WIDTH_IN
    height: float = 4.25
    map_size: float = 1.4
    map_top: float = 3.89
    sphere_gap: float = 0.17
    map_gap: float = 0.1
    axis_margin: float = 0.47
    key_height: float = 0.37
    key_thickness: float = 0.07
    key_number_gap: float = 0.05
    heart_title: float = 0.06
    heart_bottom: float = 0.29
    heart_gap: float = 0.12
    drainage_key_width: float = 2.5
    bottom_margin: float = 0.36
    letter_rise: float = 0.21
    thumbnail_row: float = 0.44
    name_row: float = 0.15
    precision_label_centre: float = 0.40
    precision_label_pad: float = 1.5
    growth_label: tuple[float, float] = (0.72, 0.03)
    growth_marker_offset: tuple[float, float] = (-0.075, 0.042)

    @property
    def map_bottom(self) -> float:
        return self.map_top - self.map_size

    @property
    def sphere_width(self) -> float:
        return self.map_size - self.sphere_gap

    @property
    def torus_left(self) -> float:
        return 0.02 + self.sphere_width + self.map_gap

    @property
    def undulate_left(self) -> float:
        return self.torus_left + self.map_size + self.map_gap

    @property
    def plot_left(self) -> float:
        return self.undulate_left + self.map_size + self.axis_margin

    @property
    def plot_width(self) -> float:
        return self.width - self.plot_left - 0.03

    @property
    def heart_top(self) -> float:
        return self.map_bottom - self.key_height - self.heart_title

    @property
    def hearts_width(self) -> float:
        return self.plot_left - self.axis_margin - self.heart_gap - 0.02


def _axes(fig: Figure, left: float, bottom: float, width: float, height: float) -> Axes:
    w, h = fig.get_size_inches()
    return fig.add_axes((left / w, bottom / h, width / w, height / h))


def _letter(fig: Figure, x: float, y: float, letter: str) -> None:
    """Letter a panel as a bold capital, with its baseline at ``y`` inches."""
    w, h = fig.get_size_inches()
    fig.text(x / w, y / h, letter.upper(), fontsize=PANEL_LABEL_SIZE, fontweight="bold",
             ha="left", va="baseline")


def _heading(ax: Axes, name: str | None, metric: str | None) -> None:
    if metric is not None:
        ax.set_title(metric, pad=2.0)
    if name is not None:
        ax.annotate(name, xy=(0.5, 1.0), xycoords="axes fraction",
                    xytext=(0.0, 2.0 + (10.0 if metric is not None else 0.0)),
                    textcoords="offset points", ha="center", va="bottom",
                    fontweight="bold", annotation_clip=False)


def _colour_scale(fig: Figure, lay: Layout, left: float, bottom: float, width: float,
                  cmap: Colormap, ends: tuple[str, str], name: str) -> Axes:
    """Draw a horizontal colour scale with its end values beside it and its name below."""
    ax = _axes(fig, left, bottom, width, lay.key_thickness)
    bar = fig.colorbar(ScalarMappable(cmap=cmap, norm=Normalize(0, 1)), cax=ax,
                       orientation="horizontal")
    bar.ax.spines["outline"].set_linewidth(0.5)
    ax.set_xticks([])
    gap = lay.key_number_gap / width
    ax.text(-gap, 0.45, ends[0], transform=ax.transAxes, ha="right", va="center_baseline")
    ax.text(1.0 + gap, 0.45, ends[1], transform=ax.transAxes, ha="left", va="center_baseline")
    ax.set_xlabel(name, labelpad=3.0)
    return ax


def _extent(u: FloatArray, v: FloatArray) -> tuple[float, float, float, float]:
    return float(u.min()), float(u.max()), float(v.min()), float(v.max())


def _normalised(cost: FloatArray, percentile: float = 70.0) -> FloatArray:
    """Scale by a percentile to preserve contrast near the route corridor."""
    return np.clip(cost / np.percentile(cost, percentile), 0.0, 1.0)


def _sphere_panels(fig: Figure, lay: Layout) -> None:
    cost, final = read_pair(checkpoints(run_dirs("sphere")[0], "sphere"))
    source, sink = cap_vertices(final)
    with_disorder = corridor(cost, source, sink, slowness(cost.point_data["g"]))
    u, v = unwrap(final.points, "sphere")

    # Use zero excess cost between antipodal caps to suppress discretisation residuals.
    plain = np.zeros(len(final.points))

    scale = np.percentile(with_disorder, 70)
    half = 0.5 * lay.sphere_width
    for row, (cost_field, label) in enumerate([(plain, PLAIN_LABEL),
                                               (with_disorder, DISORDER_LABEL)]):
        bottom = lay.map_top - half - row * (half + lay.sphere_gap)
        ax = _axes(fig, 0.02, bottom, lay.sphere_width, half)
        flat_map(ax, final, u, v, np.clip(cost_field / scale, 0, 1),
                 DISTANCE_CMAP, 0.0, 1.0, mark=channels(final), mark_color=CHANNEL, seam=0.5,
                 extent=_extent(u, v))
        _heading(ax, "sphere" if row == 0 else None, label)
    _letter(fig, 0.02, lay.map_top + lay.letter_rise, "e")


def _shape_panels(fig: Figure, lay: Layout) -> None:
    for left, (name, label, kind, letter) in zip(
            [lay.torus_left, lay.undulate_left],
            [("torus", "torus", "torus", "f"), ("surface1", "undulate", "flat", "g")]):
        cost, final = read_pair(checkpoints(run_dirs(name)[0], name))
        source, sink = cap_vertices(final)
        plain = corridor(cost, source, sink, uniform_slowness(len(cost)))
        if kind == "torus":
            u, v = unwrap(final.points, "torus")
            seam = 0.5
        else:
            u, v = final.points[:, 0], final.points[:, 1]
            seam = 10.0
        ax = _axes(fig, left, lay.map_bottom, lay.map_size, lay.map_size)
        flat_map(ax, final, u, v, _normalised(plain), DISTANCE_CMAP, 0.0, 1.0,
                 mark=channels(final), mark_color=CHANNEL, seam=seam,
                 extent=_extent(u, v))
        _heading(ax, label, PLAIN_LABEL)
        _letter(fig, left, lay.map_top + lay.letter_rise, letter)


def _summary_bars(fig: Figure, lay: Layout, regimes: dict[str, FloatArray],
                  thumbs: dict[str, FloatArray]) -> None:
    ax = _axes(fig, lay.plot_left, lay.map_bottom + lay.thumbnail_row, lay.plot_width,
               lay.map_size + 0.1 - lay.thumbnail_row)
    offset, width = 0.38, 0.36
    for i, label in enumerate(SURFACES):
        values = regimes[label]
        for column, color in enumerate([PLAIN, DISORDER]):
            v = values[:, column]
            x = i + (column - 0.5) * offset
            ax.bar(x, v.mean(), width, color=color, edgecolor="k", lw=0.5,
                   yerr=(v.std(ddof=1) if len(v) > 1 else 0), capsize=1.5,
                   error_kw=dict(lw=0.7, capthick=0.7))
    ax.axhline(1.0, color="k", ls="--", lw=0.7)
    ax.set_xticks(range(len(SURFACES)), SURFACES)
    ax.tick_params(axis="x", length=0.0)
    for tick in ax.get_xticklabels():
        tick.set_fontweight("bold")
    ax.set_ylabel("enrichment over chance")
    for spine in ("top", "right", "bottom"):
        ax.spines[spine].set_visible(False)
    ax.legend(handles=[Line2D([], [], marker="s", ls="", mfc=PLAIN, mec="k", mew=0.5,
                              ms=5, label=PLAIN_LABEL),
                       Line2D([], [], marker="s", ls="", mfc=DISORDER, mec="k", mew=0.5,
                              ms=5, label=DISORDER_LABEL)],
              loc="upper left", ncol=2, framealpha=0.0, handletextpad=0.3,
              borderaxespad=0.0, columnspacing=1.0, borderpad=0.0)

    ax.set_ylim(0, SUMMARY_TOP)
    ax.set_yticks(np.arange(0, SUMMARY_TOP + 1, 5))
    ax.set_xlim(-0.62, len(SURFACES) - 0.38)

    inch_per_x = lay.plot_width / np.ptp(ax.get_xlim())
    size = lay.thumbnail_row - lay.name_row
    for i, label in enumerate(SURFACES):
        centre = lay.plot_left + (i - ax.get_xlim()[0]) * inch_per_x
        inset = _axes(fig, centre - size / 2, lay.map_bottom, size, size)
        inset.imshow(thumbs[label], interpolation="antialiased")
        inset.set_aspect("equal", anchor="C")
        inset.set_axis_off()

    w, h = fig.get_size_inches()
    fig.text(lay.plot_left / w, (lay.map_top + 0.26) / h,
             r"$\leftarrow$ perturbation sets pattern", ha="left", va="baseline")
    fig.text((lay.plot_left + lay.plot_width) / w, (lay.map_top + 0.135) / h,
             r"geometry sets pattern $\rightarrow$", ha="right", va="baseline")
    _letter(fig, lay.plot_left - lay.axis_margin, lay.map_top + lay.letter_rise, "h")


def _snapshot_marker(step: int) -> tuple[str, str, dict[str, Any]]:
    """Marker of the curve in the score panel that scores the prediction made at this checkpoint."""
    return ("s", ONCE, dict(mew=0.0)) if step == COST_INDEX else ("o", REFRESHED, RING)


def _cardiac_panels(fig: Figure, lay: Layout, drainage: dict[str, FloatArray]) -> None:
    files = checkpoints(run_dirs("heart")[0], "heart")
    final = SurfaceMesh.from_vtu(files[-1])
    interior = ~final.boundary_vertices
    eroded_at_end = channels(final)

    _, right, up = camera(*CARDIAC_VIEW)
    xy = np.column_stack([final.points @ right, final.points @ up])
    lo, hi = xy.min(0), xy.max(0)
    pad = 0.08 * np.ptp(xy, axis=0).max()

    width = lay.hearts_width / len(CARDIAC_SNAPSHOTS)
    height = lay.heart_top - lay.heart_bottom
    surface_area = np.log10(final.vertex_area.sum())
    for col, step in enumerate(CARDIAC_SNAPSHOTS):
        state = SurfaceMesh.from_vtu(files[step])
        later_growth = interior & ~channels(state) & eroded_at_end
        ax = _axes(fig, 0.02 + col * width, lay.heart_bottom, width, height)
        surface3d(ax, final, drainage[str(step)] - surface_area, CARDIAC_VIEW, DRAINAGE_CMAP,
                  *DRAINAGE_DECADES, mark=later_growth, mark_color=CHANNEL, rings=1)
        ax.set_xlim(lo[0] - pad, hi[0] + pad)
        ax.set_ylim(lo[1] - pad, hi[1] + pad)
        _heading(ax, "cardiac" if col == 0 else None, None)
        marker, colour, edge = _snapshot_marker(step)
        beside_time = ax.transAxes + ScaledTranslation(*lay.growth_marker_offset,
                                                       fig.dpi_scale_trans)
        x, y = lay.growth_label
        ax.plot([x], [y], marker, color=colour, ms=MARKER_SIZE, transform=beside_time,
                clip_on=False, zorder=10, **edge)
        ax.text(x, y, f"$t>{step * CARDIAC_DT:g}$", transform=ax.transAxes,
                ha="left", va="baseline", color=CHANNEL)
    _letter(fig, 0.02, lay.heart_top + 0.028, "i")
    low, high = DRAINAGE_DECADES
    _colour_scale(fig, lay, 0.02 + (lay.hearts_width - lay.drainage_key_width) / 2,
                  lay.heart_bottom - 0.04 - lay.key_thickness, lay.drainage_key_width,
                  DRAINAGE_CMAP, (rf"$\leq 10^{{{low}}}$", rf"$\geq 10^{{{high}}}$"),
                  DRAINAGE_LABEL)


def _growth_panel(fig: Figure, lay: Layout, scores: dict[str, FloatArray]) -> None:
    top = lay.map_bottom - 0.24
    ax = _axes(fig, lay.plot_left, lay.bottom_margin, lay.plot_width, top - lay.bottom_margin)
    times = [float(t) for t in scores["times"]]

    for score, color, fmt, label in [
            ("ap_refreshed", REFRESHED, "o-", "eikonal, re-solved at $t$"),
            ("ap_initial", ONCE, "s--",
             f"eikonal, solved once at $t={COST_INDEX * CARDIAC_DT:g}$"),
            ("adjacent", ADJACENT, "^-.", REFERENCE_LABEL)]:
        mean = scores[score].mean(axis=1)
        ax.errorbar(times, mean, yerr=scores[score].std(axis=1, ddof=1), fmt=fmt, color=color,
                    capsize=1.5, ms=3.5, lw=1.1, label=label, elinewidth=0.7, capthick=0.7)
        if score == "ap_refreshed":
            drawn = [step * CARDIAC_DT for step in CARDIAC_SNAPSHOTS if step != COST_INDEX]
            ax.plot(drawn, [mean[times.index(t)] for t in drawn], "o", color=color,
                    ms=MARKER_SIZE, zorder=6, **RING)
    chance = scores["chance"].mean(axis=1)
    ax.plot(times, chance, ls=":", color="k", lw=0.8)
    ax.text(times[0], float(0.6 * chance[0]), "chance", ha="left", va="top")
    ax.set_yscale("log")
    ax.set_xlabel("time $t$")
    ax.set_ylabel(PRECISION_LABEL, y=lay.precision_label_centre,
                  labelpad=lay.precision_label_pad)
    ax.set_ylim(2e-4, 1.0)
    ax.set_xticks(times)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.legend(loc="lower left", framealpha=0.0, borderaxespad=0.1, handlelength=2.2)
    _letter(fig, lay.plot_left - lay.axis_margin, top + 0.05, "j")


def _colour_key(fig: Figure, lay: Layout) -> None:
    bar_left = lay.torus_left + 0.2
    bar_right = lay.undulate_left + lay.map_size - 0.2
    bottom = lay.map_bottom - 0.17
    _colour_scale(fig, lay, bar_left, bottom, bar_right - bar_left, DISTANCE_CMAP, ("0", "1"),
                  DISTANCE_LABEL)
    w, h = fig.get_size_inches()
    # The patch and its spacing are sized for smaller type than the label.
    key = fig.legend(handles=[Patch(facecolor=CHANNEL, edgecolor="none",
                                    label="full numerical model")],
                     loc="center left",
                     bbox_to_anchor=(0.02 / w, (bottom + 0.5 * lay.key_thickness) / h),
                     frameon=False, fontsize=7.0, handlelength=1.6, borderaxespad=0.0,
                     borderpad=0.0)
    for text in key.get_texts():
        text.set_fontsize(TEXT_SIZE)


def build(out_path: Path | str, refresh: bool = False) -> Path:
    regimes = regime_table(refresh)
    thumbs = shape_thumbnails(refresh)
    drainage = snapshot_drainage(refresh)
    scores = growth_table(refresh)
    lay = Layout()
    with plt.rc_context(PAPER_STYLE):
        fig = plt.figure(figsize=(lay.width, lay.height))
        _sphere_panels(fig, lay)
        _shape_panels(fig, lay)
        _summary_bars(fig, lay, regimes, thumbs)
        _cardiac_panels(fig, lay, drainage)
        _growth_panel(fig, lay, scores)
        _colour_key(fig, lay)
        fig.savefig(out_path, dpi=600)
    plt.close(fig)
    return Path(out_path)
