# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Render scalar fields as radial relief and hill-shaded maps.

Relief height represents field values.
"""

from __future__ import annotations

import numpy as np
from matplotlib.axes import Axes
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import (Colormap, LightSource, LinearSegmentedColormap,
                               ListedColormap)
from matplotlib.tri import LinearTriInterpolator, Triangulation

from .arrays import ArrayLike, BoolArray, FloatArray
from .mesh import SurfaceMesh
from .plotting import RGBA, camera

LAND = LinearSegmentedColormap.from_list("land", [
    (0.00, "#2c6e49"), (0.18, "#5aa15c"), (0.36, "#a8c26a"), (0.52, "#ddd07a"),
    (0.66, "#c69a5c"), (0.80, "#a06a45"), (0.90, "#8a7f78"), (1.00, "#f7f7f7")])

SEA = LinearSegmentedColormap.from_list("sea", [
    (0.00, "#08314f"), (0.55, "#175f8e"), (1.00, "#3d8cbb")])

SUN = (-0.5, 0.6, 0.62)


def land_sea_colormap(sea_level: float, land: Colormap = LAND,
                      sea: Colormap = SEA, steps: int = 512) -> Colormap:
    """One palette covering both tints, so a colour bar can show what was drawn."""
    level = np.linspace(0.0, 1.0, steps)
    colors = land(level)
    wet = level < sea_level
    colors[wet] = sea(np.clip(level[wet] / sea_level, 0.0, 1.0))
    return ListedColormap(colors)


def normalise(field: ArrayLike, lo_pct: float = 1.0, hi_pct: float = 99.0) -> FloatArray:
    """Rescale to 0..1 between two percentiles, so a few outliers cannot flatten the relief."""
    values = np.asarray(field, dtype=float)
    lo, hi = np.percentile(values, [lo_pct, hi_pct])
    return np.asarray(np.clip((values - lo) / max(hi - lo, 1e-12), 0.0, 1.0))


def displace(mesh: SurfaceMesh, height: FloatArray, amplitude: float) -> SurfaceMesh:
    """Radial displacement = height * amplitude * mean radius; exaggeration is arbitrary."""
    radius = np.linalg.norm(mesh.points, axis=1)
    outward = mesh.points / radius[:, None]
    return SurfaceMesh(mesh.points + outward * (amplitude * radius.mean() * height)[:, None],
                       mesh.triangles)


def relief(ax: Axes, mesh: SurfaceMesh, height: ArrayLike, view: tuple[float, float],
           sea_level: float, amplitude: float = 0.08,
           light: tuple[float, float, float] = SUN, cmap: Colormap = LAND,
           ambient: float = 0.42, zoom: float = 1.0) -> None:
    """Render radial relief with a fixed light direction to reveal height variations."""
    h = normalise(height)
    raised = displace(mesh, h, amplitude)
    direction, right, up = camera(*view)
    points = raised.points
    xy = np.column_stack([points @ right, points @ up])

    visible = raised.tri_normal @ direction > 0

    per_triangle = h[raised.triangles].mean(1)
    colors = land_sea_colormap(sea_level, cmap)(per_triangle)

    lamp = np.asarray(light, dtype=float)
    lamp /= np.linalg.norm(lamp)
    shade = np.clip(raised.tri_normal @ lamp, 0.0, 1.0)
    colors[:, :3] *= (ambient + (1.0 - ambient) * shade)[:, None]

    tri = raised.triangles[visible]
    order = np.argsort((points @ direction)[tri].mean(1))
    ax.add_collection(PolyCollection(list(xy[tri][order]), facecolors=colors[visible][order],
                                     edgecolors="none", antialiased=False, rasterized=True))
    span = np.linalg.norm(points - points.mean(0), axis=1).max() / zoom
    centre = xy.mean(0)
    ax.set_xlim(centre[0] - span, centre[0] + span)
    ax.set_ylim(centre[1] - span, centre[1] + span)
    ax.set_aspect("equal")
    ax.set_axis_off()


def _front_facing_edges(mesh: SurfaceMesh, points: FloatArray,
                        direction: FloatArray) -> BoolArray:
    outward = points / np.linalg.norm(points, axis=1)[:, None]
    a, b = mesh.edges[:, 0], mesh.edges[:, 1]
    return np.asarray(((outward[a] + outward[b]) @ direction) > 0.0)


def network_lines(ax: Axes, mesh: SurfaceMesh, height: ArrayLike, member: BoolArray,
                  view: tuple[float, float], amplitude: float = 0.08,
                  color: RGBA | str = "#8c1d40", width: float = 0.45) -> None:
    points = displace(mesh, normalise(height), amplitude).points
    direction, right, up = camera(*view)
    xy = np.column_stack([points @ right, points @ up])
    a, b = mesh.edges[:, 0], mesh.edges[:, 1]
    keep = member[a] & member[b] & _front_facing_edges(mesh, points, direction)
    if keep.any():
        ax.add_collection(LineCollection(list(np.stack([xy[a[keep]], xy[b[keep]]], 1)),
                                         colors=color, linewidths=width, zorder=5,
                                         capstyle="round", rasterized=True))


def _seam(mesh: SurfaceMesh, u: FloatArray, v: FloatArray, fraction: float) -> BoolArray:
    return np.asarray((np.ptp(u[mesh.triangles], axis=1) > fraction * np.ptp(u)) |
                      (np.ptp(v[mesh.triangles], axis=1) > fraction * np.ptp(v)))


def map_patches(ax: Axes, mesh: SurfaceMesh, u: FloatArray, v: FloatArray,
                member: BoolArray, color: RGBA | str, seam_fraction: float = 0.5,
                zorder: int = 4) -> None:
    selected = (member[mesh.triangles].mean(1) > 0.5) & ~_seam(mesh, u, v, seam_fraction)
    if selected.any():
        ax.add_collection(PolyCollection(list(np.stack([u, v], 1)[mesh.triangles[selected]]),
                                         facecolors=[color], edgecolors="none",
                                         antialiased=False, zorder=zorder, rasterized=True))


def hypsometric_map(ax: Axes, mesh: SurfaceMesh, field: ArrayLike, u: FloatArray,
                    v: FloatArray, resolution: tuple[int, int] = (1600, 800),
                    azimuth: float = 315.0, altitude: float = 45.0,
                    vertical_exaggeration: float = 30.0, cmap: Colormap = LAND,
                    sea_level: float = 0.02,
                    seam_fraction: float = 0.5) -> Triangulation:
    """Interpolate to a raster for hill shading; return the mesh triangulation for contours."""
    triangulation = Triangulation(u, v, mesh.triangles)
    triangulation.set_mask(_seam(mesh, u, v, seam_fraction))

    h = normalise(field)
    gx = np.linspace(u.min(), u.max(), resolution[0])
    gy = np.linspace(v.min(), v.max(), resolution[1])
    sampled = LinearTriInterpolator(triangulation, h)(*np.meshgrid(gx, gy))
    outside = sampled.filled(np.nan)
    grid = np.where(np.isfinite(outside), outside, np.nanmedian(outside))

    rgb = land_sea_colormap(sea_level, cmap)(grid)[..., :3]
    shaded = LightSource(azdeg=azimuth, altdeg=altitude).shade_rgb(
        rgb, grid, vert_exag=vertical_exaggeration, blend_mode="soft")
    ax.imshow(shaded, origin="lower", extent=(gx.min(), gx.max(), gy.min(), gy.max()),
              aspect="equal", interpolation="bilinear", zorder=0)
    return triangulation
