# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Render geometry thumbnails for figure labels."""

from __future__ import annotations

import io

import matplotlib.pyplot as plt
import numpy as np

from .arrays import FloatArray
from .cache import cached_arrays
from .mesh import SurfaceMesh
from .plotting import surface3d
from .scenarios import checkpoints, run_dirs

plt.switch_backend("Agg")

VIEWS = {"sphere": (12.0, -80.0), "torus": (58.0, -90.0), "cardiac": (25.0, 0.0)}

SHAPES = {"sphere": "sphere", "torus": "torus", "cardiac": "heart"}
"""Scenario whose mesh is drawn for each label."""

SHEET_VIEW = (32.0, -60.0)

SHEET_AMPLITUDE = 0.12


def sheet(amplitude: float, periods: float = 1.5, cells: int = 60) -> SurfaceMesh:
    """Schematic sheet; exaggerated sinusoidal relief distinguishes it at thumbnail size."""
    x, y = np.meshgrid(np.linspace(0.0, 1.0, cells + 1), np.linspace(0.0, 1.0, cells + 1))
    z = amplitude * np.sin(2 * np.pi * periods * x) * np.sin(2 * np.pi * periods * y)
    index = np.arange((cells + 1) ** 2).reshape(cells + 1, cells + 1)
    a, b, c, d = index[:-1, :-1], index[:-1, 1:], index[1:, 1:], index[1:, :-1]
    triangles = np.concatenate([np.stack([a, b, c], -1).reshape(-1, 3),
                                np.stack([a, c, d], -1).reshape(-1, 3)])
    return SurfaceMesh(np.column_stack([x.ravel(), y.ravel(), z.ravel()]), triangles)


SHADE = 0.8


def render(mesh: SurfaceMesh, view: tuple[float, float], pixels: int = 280) -> FloatArray:
    """Draw one shape, shaded only, on a transparent background as an RGBA image."""
    inches = 2.2
    fig = plt.figure(figsize=(inches, inches), dpi=pixels / inches)
    ax = fig.add_axes((0, 0, 1, 1))
    surface3d(ax, mesh, np.full(len(mesh.points), SHADE), view, "bone", 0.0, 1.0)
    ax.set_axis_off()
    fig.patch.set_alpha(0.0)
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", transparent=True, dpi=pixels / inches)
    plt.close(fig)
    buffer.seek(0)
    image = plt.imread(buffer)
    # Crop transparent margins to give shapes comparable display sizes.
    rows, cols = np.nonzero(image[..., 3] > 0)
    return np.asarray(image[rows.min():rows.max() + 1, cols.min():cols.max() + 1])


def build() -> dict[str, FloatArray]:
    """Render one thumbnail per geometry, keyed by the labels used in the summary bars."""
    images = {}
    for label, name in SHAPES.items():
        mesh = SurfaceMesh.from_vtu(checkpoints(run_dirs(name)[0], name)[-1])
        images[label] = render(mesh, VIEWS[label])
    images["undulate"] = render(sheet(SHEET_AMPLITUDE), SHEET_VIEW)
    return images


def shape_thumbnails(refresh: bool = False) -> dict[str, FloatArray]:
    """Cache geometry thumbnails."""
    return cached_arrays("shapes", build, refresh)
