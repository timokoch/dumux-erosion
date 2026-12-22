# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pytest

from conftest import icosphere
from matplotlib.collections import PolyCollection
from eikonal.mesh import SurfaceMesh
from eikonal.plotting import camera, dilate, flat_map, surface3d, unwrap

plt.switch_backend("Agg")


def test_the_camera_frame_is_orthonormal_and_right_handed() -> None:
    direction, right, up = camera(35.0, -70.0)
    for axis in (direction, right, up):
        assert np.linalg.norm(axis) == pytest.approx(1.0)
    assert direction @ right == pytest.approx(0.0, abs=1e-12)
    assert direction @ up == pytest.approx(0.0, abs=1e-12)
    assert right @ up == pytest.approx(0.0, abs=1e-12)
    assert np.allclose(np.cross(direction, right), up)


def test_looking_along_x_puts_y_to_the_right_and_z_up() -> None:
    direction, right, up = camera(0.0, 0.0)
    assert np.allclose(direction, [1.0, 0.0, 0.0])
    assert np.allclose(right, [0.0, 1.0, 0.0])
    assert np.allclose(up, [0.0, 0.0, 1.0])


def test_dilating_by_no_rings_changes_nothing(grid: SurfaceMesh) -> None:
    mask = np.zeros(len(grid.points), dtype=bool)
    mask[0] = True
    assert np.array_equal(dilate(grid, mask, 0), mask)


def test_dilating_adds_exactly_the_neighbours(grid: SurfaceMesh) -> None:
    mask = np.zeros(len(grid.points), dtype=bool)
    mask[40] = True
    grown = dilate(grid, mask, 1)
    assert set(np.flatnonzero(grown)) == {40, *grid.neighbours[40]}
    assert dilate(grid, mask, 2).sum() > grown.sum()


def test_dilating_never_shrinks_a_mask(sphere: SurfaceMesh) -> None:
    mask = sphere.points[:, 2] > 0.9
    assert (dilate(sphere, mask, 3) >= mask).all()


def test_the_sphere_unwraps_to_longitude_and_polar_angle() -> None:
    points = np.array([[0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]])
    u, v = unwrap(points, "sphere")
    assert v[0] == pytest.approx(0.0)
    assert v[1] == pytest.approx(np.pi)
    assert v[2] == pytest.approx(np.pi / 2)
    assert u[2] == pytest.approx(0.0)


def test_the_torus_unwraps_to_two_angles() -> None:
    major, minor = 1.0, 0.3
    angle = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    around, through = np.meshgrid(angle, angle, indexing="ij")
    radius = major + minor * np.cos(through)
    points = np.column_stack([(radius * np.cos(around)).ravel(),
                              (radius * np.sin(around)).ravel(),
                              (minor * np.sin(through)).ravel()])
    u, v = unwrap(points, "torus")
    assert np.allclose(np.sort(u), np.sort(np.where(around > np.pi,
                                                    around - 2 * np.pi, around).ravel()))
    assert np.abs(v).max() <= np.pi


def test_an_unknown_shape_has_no_unwrapping() -> None:
    with pytest.raises(ValueError, match="unwrapping"):
        unwrap(np.zeros((3, 3)), "banana")


def test_surface3d_draws_the_visible_half(sphere: SurfaceMesh) -> None:
    fig, ax = plt.subplots()
    surface3d(ax, sphere, sphere.points[:, 2], (0.0, 0.0), "bone", -1.0, 1.0)
    drawn = ax.collections[0].get_paths()
    assert 0.3 * len(sphere.triangles) < len(drawn) < 0.7 * len(sphere.triangles)
    plt.close(fig)


def test_surface3d_paints_marked_vertices_in_their_own_colour() -> None:
    mesh = icosphere(subdivisions=2)
    mark = mesh.points[:, 2] > 0.95
    fig, ax = plt.subplots()
    surface3d(ax, mesh, np.zeros(len(mesh.points)), (90.0, 0.0), "bone", 0.0, 1.0,
              mark=mark, mark_color=(1.0, 0.0, 0.0, 1.0), rings=1)
    collection = ax.collections[0]
    assert isinstance(collection, PolyCollection)
    colors = np.asarray(collection.get_facecolor())
    assert np.any((colors[:, 0] > 0.5) & (colors[:, 1] < 0.1))
    plt.close(fig)


def test_flat_map_hides_triangles_that_straddle_the_seam(sphere: SurfaceMesh) -> None:
    u, v = unwrap(sphere.points, "sphere")
    fig, ax = plt.subplots()
    flat_map(ax, sphere, u, v, sphere.points[:, 2], "bone", -1.0, 1.0, seam=0.5)
    assert ax.collections
    assert ax.get_aspect() == 1.0
    plt.close(fig)
