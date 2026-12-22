# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pytest

from eikonal.mesh import SurfaceMesh
from eikonal.plotting import unwrap
from eikonal.relief import (displace, hypsometric_map, land_sea_colormap, map_patches,
                            network_lines, normalise, relief)

plt.switch_backend("Agg")


def test_normalise_spans_the_unit_interval() -> None:
    values = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    scaled = normalise(values, 0.0, 100.0)
    assert scaled.min() == pytest.approx(0.0)
    assert scaled.max() == pytest.approx(1.0)
    assert (np.diff(scaled) > 0).all()


def test_normalise_clips_outliers_rather_than_flattening_the_rest() -> None:
    bulk = np.linspace(0.0, 1.0, 1000)
    scaled = normalise(np.concatenate([bulk, np.full(5, 1000.0)]))
    assert (scaled[-5:] == pytest.approx(1.0))
    assert scaled[:1000].max() > 0.99


def test_displacement_raises_by_the_height_and_leaves_zero_alone(sphere: SurfaceMesh) -> None:
    height = normalise(sphere.points[:, 2])
    raised = displace(sphere, height, 0.1)
    radius = np.linalg.norm(raised.points, axis=1)
    assert radius == pytest.approx(1.0 + 0.1 * height)
    assert np.allclose(displace(sphere, np.zeros(len(sphere.points)), 0.1).points,
                       sphere.points)


def test_displacement_keeps_the_direction_of_every_vertex(sphere: SurfaceMesh) -> None:
    raised = displace(sphere, normalise(sphere.points[:, 0]), 0.2)
    before = sphere.points / np.linalg.norm(sphere.points, axis=1)[:, None]
    after = raised.points / np.linalg.norm(raised.points, axis=1)[:, None]
    assert np.allclose(before, after)


def test_relief_draws_the_visible_half_only(sphere: SurfaceMesh) -> None:
    fig, ax = plt.subplots()
    relief(ax, sphere, sphere.points[:, 2], (0.0, 0.0), 0.25, amplitude=0.1)
    drawn = len(ax.collections[0].get_paths())
    assert 0.3 * len(sphere.triangles) < drawn < 0.7 * len(sphere.triangles)
    plt.close(fig)


def test_sea_level_tints_the_low_ground_differently(sphere: SurfaceMesh) -> None:
    height = sphere.points[:, 2]
    fig, ax = plt.subplots()
    relief(ax, sphere, height, (0.0, 0.0), 0.25, amplitude=0.05)
    colors = np.asarray(ax.collections[0].get_facecolor())
    blue = (colors[:, 2] > colors[:, 0] * 1.5) & (colors[:, 2] > colors[:, 1] * 1.2)
    assert blue.any()
    plt.close(fig)


def test_channels_draw_as_line_work_on_the_relief(sphere: SurfaceMesh) -> None:
    height = sphere.points[:, 2]
    fig, ax = plt.subplots()
    relief(ax, sphere, height, (0.0, 0.0), 0.25, amplitude=0.08)
    network_lines(ax, sphere, height, sphere.points[:, 0] > 0.8, (0.0, 0.0), amplitude=0.08)
    assert len(ax.collections) == 2
    assert len(ax.collections[1].get_paths()) > 0
    plt.close(fig)


def test_the_unrolled_map_is_shaded_and_carries_its_triangulation(sphere: SurfaceMesh) -> None:
    longitude, polar = unwrap(sphere.points, "sphere")
    latitude = 0.5 * np.pi - polar
    fig, ax = plt.subplots()
    triangulation = hypsometric_map(ax, sphere, sphere.points[:, 2], longitude, latitude,
                                    resolution=(120, 60))
    image = np.asarray(ax.images[0].get_array())
    assert image.shape == (60, 120, 3)
    assert np.isfinite(image).all()
    assert triangulation.mask is not None

    map_patches(ax, sphere, longitude, latitude, sphere.points[:, 2] > 0.5, "#8c1d40")
    assert ax.collections
    plt.close(fig)


def test_the_palette_switches_tint_exactly_at_the_given_level() -> None:
    palette = land_sea_colormap(0.3)
    assert palette(0.29)[2] > palette(0.29)[0] * 1.5
    assert palette(0.31)[1] > palette(0.31)[2]
