# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Render surface fields by depth-sorted projection or unwrapped maps."""

from __future__ import annotations

from typing import Any

import matplotlib
import numpy as np
from matplotlib.axes import Axes
from matplotlib.collections import PolyCollection
from matplotlib.colors import Colormap
from matplotlib.tri import Triangulation

from .arrays import ArrayLike, BoolArray, FloatArray
from .mesh import SurfaceMesh

RGBA = tuple[float, float, float, float]

TEXT_SIZE = 8.0
"""Type size of the figures at their printed size, that of the caption text."""

PAPER_STYLE: dict[Any, Any] = {
    "font.family": "serif", "font.serif": ["Times New Roman", "Times", "STIXGeneral"],
    "mathtext.fontset": "stix", "pdf.fonttype": 42,
    "font.size": TEXT_SIZE, "axes.labelsize": TEXT_SIZE, "axes.titlesize": TEXT_SIZE,
    "xtick.labelsize": TEXT_SIZE, "ytick.labelsize": TEXT_SIZE, "legend.fontsize": TEXT_SIZE,
    "axes.linewidth": 0.6, "lines.linewidth": 1.0,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.major.pad": 2.0, "ytick.major.pad": 2.0, "axes.labelpad": 2.5}
"""Type and line weights of the manuscript figures, at their printed size."""

PANEL_LABEL_SIZE = 10.0
TEXT_WIDTH_IN = 487.56 / 72.0
"""Width of a two-column figure of the manuscript."""


def panel_label(ax: Axes, letter: str, dx: float = -2.0, dy: float = 2.0) -> None:
    """Letter a panel as ``(a)`` at its top left corner, offset in points."""
    ax.annotate(f"({letter})", xy=(0.0, 1.0), xycoords="axes fraction",
                xytext=(dx, dy), textcoords="offset points", ha="right", va="bottom",
                fontsize=PANEL_LABEL_SIZE, annotation_clip=False)


def camera(elevation_deg: float, azimuth_deg: float) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Orthonormal view frame: viewing direction, and the right and up axes of the image."""
    e, a = np.radians(elevation_deg), np.radians(azimuth_deg)
    direction = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
    right = np.cross(np.array([0.0, 0.0, 1.0]), direction)
    right /= np.linalg.norm(right)
    return direction, right, np.cross(direction, right)


def dilate(mesh: SurfaceMesh, mask: ArrayLike, rings: int) -> BoolArray:
    """Widen a vertex mask by edge rings to keep narrow channels visible."""
    grown = np.asarray(mask, dtype=bool).copy()
    a, b = mesh.edges[:, 0], mesh.edges[:, 1]
    for _ in range(rings):
        wider = grown.copy()
        wider[b[grown[a]]] = True
        wider[a[grown[b]]] = True
        grown = wider
    return grown


def unwrap(points: FloatArray, kind: str) -> tuple[FloatArray, FloatArray]:
    """Sphere: longitude and polar angle; torus: ring and tube angles."""
    x, y, z = points.T
    if kind == "sphere":
        return (np.arctan2(z, x),
                np.arccos(np.clip(y / np.linalg.norm(points, axis=1), -1, 1)))
    if kind == "torus":
        rho = np.hypot(x, y)
        return np.arctan2(y, x), np.arctan2(z, rho - 0.5 * (rho.max() + rho.min()))
    raise ValueError(f"no unwrapping defined for {kind!r}")


def surface3d(ax: Axes, mesh: SurfaceMesh, field: FloatArray,
              view: tuple[float, float], cmap: str | Colormap, vmin: float, vmax: float,
              mark: BoolArray | None = None, mark_color: RGBA = (1.0, 0.1, 0.1, 1.0),
              rings: int = 2) -> None:
    """Cull back faces, draw triangles far-to-near, and overlay marked vertices."""
    direction, right, up = camera(*view)
    points = mesh.points
    xy = np.column_stack([points @ right, points @ up])

    facing = mesh.tri_normal @ direction
    visible = facing > 0

    per_triangle = field[mesh.triangles].mean(1)
    colors = matplotlib.colormaps.get_cmap(cmap)(
        np.clip((per_triangle - vmin) / max(vmax - vmin, 1e-12), 0, 1))
    if mark is not None:
        colors[dilate(mesh, mark, rings)[mesh.triangles].mean(1) > 0.5] = mark_color
    colors[:, :3] *= (0.55 + 0.45 * np.abs(facing))[:, None]

    tri = mesh.triangles[visible]
    order = np.argsort((points @ direction)[tri].mean(1))
    ax.add_collection(PolyCollection(list(xy[tri][order]), facecolors=colors[visible][order],
                                     edgecolors="none", antialiased=False, rasterized=True))

    radius = np.linalg.norm(points - points.mean(0), axis=1).max()
    centre = xy.mean(0)
    ax.set_xlim(centre[0] - radius, centre[0] + radius)
    ax.set_ylim(centre[1] - radius, centre[1] + radius)
    ax.set_aspect("equal")
    ax.set_axis_off()


def flat_map(ax: Axes, mesh: SurfaceMesh, u: FloatArray, v: FloatArray,
             field: FloatArray, cmap: str | Colormap, vmin: float, vmax: float,
             mark: BoolArray | None = None, mark_color: RGBA = (0.0, 0.0, 0.0, 1.0),
             rings: int = 0, seam: float = 0.5,
             extent: tuple[float, float, float, float] | None = None) -> None:
    """Draw unwrapped fields, masking seam-spanning triangles; seam > 1 disables masking."""
    triangulation = Triangulation(u, v, mesh.triangles)
    straddling = ((np.ptp(u[mesh.triangles], axis=1) > seam * np.ptp(u)) |
                  (np.ptp(v[mesh.triangles], axis=1) > seam * np.ptp(v)))
    triangulation.set_mask(straddling)
    ax.tripcolor(triangulation, field, cmap=cmap, vmin=vmin, vmax=vmax,
                 shading="gouraud", rasterized=True)
    if mark is not None:
        hit = dilate(mesh, mark, rings)[mesh.triangles].mean(1) > 0.5
        selected = (~straddling) & hit
        ax.add_collection(PolyCollection(list(np.stack([u, v], 1)[mesh.triangles[selected]]),
                                         facecolors=[mark_color], edgecolors="none",
                                         antialiased=False, zorder=3, rasterized=True))
    if extent:
        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_aspect("equal")
