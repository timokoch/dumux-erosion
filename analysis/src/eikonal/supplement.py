# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Draw sphere channels over excess route cost as relief.

Excess cost removes the source-to-sink trend so the route corridor is visible.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, to_rgba
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .arrays import FloatArray
from .cache import cached_arrays
from .mesh import SurfaceMesh
from .model import slowness
from .plotting import PAPER_STYLE, panel_label, surface3d, unwrap
from .relief import (hypsometric_map, land_sea_colormap, map_patches, network_lines,
                     normalise, relief)
from .scenarios import cap_vertices, channels, checkpoints, read_pair, run_dirs
from .solver import fast_marching

plt.switch_backend("Agg")

CHANNEL = to_rgba("#a64dff")
VIEW = (20.0, -55.0)
AMPLITUDE = 0.10
SOLIDITY_RANGE = (0.2, 1.0)
LAYOUT_IN = (16.6 / 2.54, 6.9)
"""Size at which the panels are laid out, before the figure is scaled to SI_WIDTH_IN."""
SI_WIDTH_IN = 505.69 / 72.0
"""Text width of the supplementary information."""
PAD_IN = 0.02
CORRIDOR_QUANTILE = 30.0
"""Area percentile defining the corridor shown below sea level."""


def sphere_landscape() -> dict[str, FloatArray]:
    """Solve the sphere run once and keep what the figure draws."""
    cost, final = read_pair(checkpoints(run_dirs("sphere")[0], "sphere"))
    source, sink = cap_vertices(final)
    n = slowness(cost.point_data["g"])
    through = (fast_marching(cost, source, n) + fast_marching(cost, sink, n))
    cheapest = float(through[np.isfinite(through)].min())
    return {"points": final.points, "triangles": final.triangles.astype(float),
            "excess": through - cheapest, "cheapest_route": np.array([cheapest]),
            "phi": final.point_data["phi"], "channel": channels(final).astype(float)}


def _fit_width(fig: Figure, width: float) -> None:
    """Scale the figure until its tight bounding box with padding is ``width`` inches wide."""
    for _ in range(6):
        fig.canvas.draw()
        tight = fig.get_tightbbox().width + 2.0 * PAD_IN
        if abs(tight - width) < 1e-3:
            return
        w, h = fig.get_size_inches()
        fig.set_size_inches(float(w) * width / tight, float(h) * width / tight)
    raise RuntimeError(f"figure is {tight:.4f} in wide instead of {width:.4f} in")


def build(out_path: Path | str, refresh: bool = False) -> Path:
    data = cached_arrays("supplement_sphere", sphere_landscape, refresh)
    mesh = SurfaceMesh(data["points"], data["triangles"].astype(np.int64))
    excess = data["excess"]
    channel = data["channel"].astype(bool)
    cheapest = float(data["cheapest_route"][0])

    sea = float(np.percentile(normalise(excess), CORRIDOR_QUANTILE))
    lo, hi = np.percentile(excess, [1.0, 99.0])
    detour = Normalize(100.0 * lo / cheapest, 100.0 * hi / cheapest)

    with plt.rc_context(PAPER_STYLE):
        fig = plt.figure(figsize=LAYOUT_IN)
        gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.62], hspace=0.1, wspace=0.03,
                              left=0.02, right=0.995, top=0.98, bottom=0.02)

        ax_surface = fig.add_subplot(gs[0, 0])
        surface3d(ax_surface, mesh, data["phi"], VIEW, "bone", *SOLIDITY_RANGE, mark=channel,
                  mark_color=CHANNEL, rings=1)
        left, right = ax_surface.get_xlim()
        pad = 0.5 * AMPLITUDE * (right - left)
        ax_surface.set_xlim(left - pad, right + pad)
        bottom, top = ax_surface.get_ylim()
        ax_surface.set_ylim(bottom - pad, top + pad)
        panel_label(ax_surface, "a", dx=0.0, dy=-9.0)

        raised = []
        for col, overlay in enumerate([False, True], start=1):
            ax = fig.add_subplot(gs[0, col])
            relief(ax, mesh, excess, VIEW, sea, amplitude=AMPLITUDE)
            if overlay:
                network_lines(ax, mesh, excess, channel, VIEW, amplitude=AMPLITUDE,
                              color=CHANNEL, width=0.35)
            panel_label(ax, "bc"[col - 1], dx=0.0, dy=-9.0)
            raised.append(ax)

        ax_map = fig.add_subplot(gs[1, :])
        longitude, polar = unwrap(mesh.points, "sphere")
        latitude = 0.5 * np.pi - polar
        triangulation = hypsometric_map(ax_map, mesh, excess, longitude, latitude,
                                        sea_level=sea, vertical_exaggeration=18.0)
        ax_map.tricontour(triangulation, normalise(excess),
                          levels=np.linspace(0.05, 0.95, 10), colors="k", linewidths=0.2,
                          alpha=0.3)
        map_patches(ax_map, mesh, longitude, latitude, channel, CHANNEL, zorder=5)
        ax_map.set_xlim(longitude.min(), longitude.max())
        ax_map.set_ylim(latitude.min(), latitude.max())
        ax_map.set_xticks([])
        ax_map.set_yticks([])
        for spine in ax_map.spines.values():
            spine.set_linewidth(0.5)
        panel_label(ax_map, "d", dx=-2.0, dy=1.0)
        ax_map.legend(handles=[Line2D([], [], color=CHANNEL, lw=2.0,
                                      label="full numerical model")],
                      loc="lower left", bbox_to_anchor=(0.03, 1.0), frameon=False,
                      handlelength=1.8, borderaxespad=0.1)

        bar = fig.colorbar(ScalarMappable(cmap="bone", norm=Normalize(*SOLIDITY_RANGE)),
                           ax=ax_surface, orientation="horizontal", fraction=0.045, pad=0.02)
        bar.set_label(r"solid fraction $\phi$")
        bar.ax.spines["outline"].set_linewidth(0.5)

        bar = fig.colorbar(ScalarMappable(cmap=land_sea_colormap(sea), norm=detour),
                           ax=raised, orientation="horizontal", fraction=0.045, pad=0.02)
        bar.set_label(r"excess distance $\Delta S$, % of the shortest path" "\n"
                      r"$\Delta S = S_{\mathrm{in}} + S_{\mathrm{out}} - \min\,"
                      r"(S_{\mathrm{in}} + S_{\mathrm{out}})$,  "
                      r"$\|\nabla S\| = \sqrt{\psi(g)}$")
        bar.ax.spines["outline"].set_linewidth(0.5)
        bar.ax.axvline(detour.inverse(sea), color="k", lw=0.8)

        _fit_width(fig, SI_WIDTH_IN)
        fig.savefig(out_path, dpi=600, bbox_inches="tight", pad_inches=PAD_IN)
    plt.close(fig)
    return Path(out_path)
