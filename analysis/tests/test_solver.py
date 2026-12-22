# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

import numpy as np
import pytest

from conftest import grid_mesh, half_plane_mesh, hyperbolic_distance
from eikonal.mesh import SurfaceMesh
from eikonal.solver import fast_marching


def test_the_source_costs_zero_and_everything_else_more(grid: SurfaceMesh) -> None:
    cost = fast_marching(grid, np.array([0]), 1.0)
    assert cost[0] == 0.0
    assert (cost[1:] > 0).all()
    assert np.isfinite(cost).all()


def test_on_a_flat_grid_the_cost_is_euclidean_distance() -> None:
    mesh = grid_mesh(n=40)
    cost = fast_marching(mesh, np.array([0]), 1.0)
    exact = np.linalg.norm(mesh.points - mesh.points[0], axis=1)

    away = exact > 0.1 # near the source a cell is a big relative step
    error = np.abs(cost[away] - exact[away]) / exact[away]
    assert error.max() < 0.04
    assert error.mean() < 0.01


def test_the_solution_scales_with_the_slowness(grid: SurfaceMesh) -> None:
    plain = fast_marching(grid, np.array([0]), 1.0)
    slower = fast_marching(grid, np.array([0]), 3.0)
    assert np.allclose(slower, 3.0 * plain)


def test_a_cheap_lane_beats_the_straight_route() -> None:
    mesh = grid_mesh(n=24)
    lane = np.isclose(mesh.points[:, 1], 0.0)
    slowness = np.where(lane, 0.1, 1.0)

    corner = int(np.argmin(np.linalg.norm(mesh.points - [0.0, 0.0, 0.0], axis=1)))
    far = int(np.argmin(np.linalg.norm(mesh.points - [1.0, 0.0, 0.0], axis=1)))
    detoured = fast_marching(mesh, np.array([corner]), slowness)[far]
    direct = fast_marching(mesh, np.array([corner]), 1.0)[far]
    assert detoured < 0.2 * direct


def test_a_second_source_gives_the_cost_of_the_cheaper_route(grid: SurfaceMesh) -> None:
    """Near the equal-distance line, upwind vertices from both sources can lower
    cost by a discretisation error; compare equality only away from that line.
    """
    a, b = 0, len(grid.points) - 1
    both = fast_marching(grid, np.array([a, b]), 1.0)
    from_a = fast_marching(grid, np.array([a]), 1.0)
    from_b = fast_marching(grid, np.array([b]), 1.0)
    nearest = np.minimum(from_a, from_b)

    assert (both <= nearest + 1e-12).all()
    clearly_nearer = np.abs(from_a - from_b) > 0.2
    assert np.allclose(both[clearly_nearer], nearest[clearly_nearer])


def test_unroutable_vertices_stay_at_infinity() -> None:
    points = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                       [9.0, 9.0, 0.0], [10.0, 9.0, 0.0], [9.0, 10.0, 0.0]])
    triangles = np.array([[0, 1, 2], [3, 4, 5]], dtype=np.int64)
    cost = fast_marching(SurfaceMesh(points, triangles), np.array([0]), 1.0)
    assert np.isfinite(cost[:3]).all()
    assert np.isinf(cost[3:]).all()


def test_on_a_sphere_the_far_side_is_half_a_great_circle(sphere: SurfaceMesh) -> None:
    north = int(np.argmax(sphere.points[:, 2]))
    cost = fast_marching(sphere, np.array([north]), 1.0)
    south = int(np.argmin(sphere.points[:, 2]))
    assert cost[south] == pytest.approx(np.pi, rel=0.02)


def test_on_a_sphere_the_cost_follows_the_polar_angle(sphere: SurfaceMesh) -> None:
    north = int(np.argmax(sphere.points[:, 2]))
    cost = fast_marching(sphere, np.array([north]), 1.0)
    exact = np.arccos(np.clip(sphere.points @ sphere.points[north], -1.0, 1.0))

    away = exact > 0.3
    assert np.abs(cost[away] - exact[away]).max() / np.pi < 0.02


def test_edges_alone_would_overestimate_the_diagonal() -> None:
    mesh = grid_mesh(n=20)
    corner = int(np.argmax(mesh.points[:, 0] + mesh.points[:, 1]))
    across = mesh.points[:, 0] > mesh.points[:, 1]
    cost = fast_marching(mesh, np.array([0]), 1.0)
    exact = np.linalg.norm(mesh.points - mesh.points[0], axis=1)

    assert cost[corner] == pytest.approx(np.sqrt(2.0), rel=0.01)
    assert (cost[across] < exact[across] * 1.05).all()


def test_the_slowness_acts_as_a_conformal_factor() -> None:
    """n = 1/y gives the hyperbolic metric, whose distances are known analytically."""
    mesh, height = half_plane_mesh()
    source = np.array([int(np.argmin(np.linalg.norm(
        mesh.points[:, :2] - [0.0, 1.0], axis=1)))])

    cost = fast_marching(mesh, source, 1.0 / height)
    exact = hyperbolic_distance(mesh.points[source[0], :2], mesh.points[:, :2])

    far = exact > 1.0
    error = np.abs(cost[far] - exact[far]) / exact[far]
    assert np.median(error) < 0.02
    assert error.max() < 0.10


def test_the_cheapest_route_bulges_where_the_metric_is_cheap() -> None:
    """The hyperbolic geodesic is a semicircle normal to the boundary y = 0."""
    mesh, height = half_plane_mesh()
    ends = [int(np.argmin(np.linalg.norm(mesh.points[:, :2] - p, axis=1)))
            for p in ([-1.5, 1.0], [1.5, 1.0])]
    straight = 3.0 # integral of 1/y along y = 1
    cost = fast_marching(mesh, np.array([ends[0]]), 1.0 / height)[ends[1]]
    exact = float(hyperbolic_distance(mesh.points[ends[0], :2], mesh.points[ends[1], :2])[0])

    assert cost == pytest.approx(exact, rel=0.01)
    assert cost < 0.85 * straight
