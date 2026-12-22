# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

import numpy as np
import pytest

from conftest import grid_mesh
from eikonal.arrays import IntArray
from eikonal.mesh import SurfaceMesh
from eikonal.routes import excess_cost, flow_accumulation
from eikonal.solver import fast_marching


def _left_to_right(mesh: SurfaceMesh) -> tuple[IntArray, IntArray]:
    x = mesh.points[:, 0]
    return np.where(x == x.min())[0], np.where(x == x.max())[0]


def test_excess_cost_vanishes_on_the_cheapest_route(grid: SurfaceMesh) -> None:
    left, right = _left_to_right(grid)
    excess = excess_cost(fast_marching(grid, left, 1.0), fast_marching(grid, right, 1.0))
    assert excess.min() == pytest.approx(0.0)
    assert (excess >= 0).all()


def test_excess_cost_is_flat_when_every_route_is_equally_good(grid: SurfaceMesh) -> None:
    left, right = _left_to_right(grid)
    excess = excess_cost(fast_marching(grid, left, 1.0), fast_marching(grid, right, 1.0))
    assert excess.max() < 0.01


def test_excess_cost_grows_with_the_detour() -> None:
    mesh = grid_mesh(n=20)
    inlet = np.array([int(np.argmin(np.linalg.norm(mesh.points - [0.0, 0.5, 0.0], axis=1)))])
    outlet = np.array([int(np.argmin(np.linalg.norm(mesh.points - [1.0, 0.5, 0.0], axis=1)))])
    excess = excess_cost(fast_marching(mesh, inlet, 1.0), fast_marching(mesh, outlet, 1.0))

    on_the_line = np.abs(mesh.points[:, 1] - 0.5) < 1e-9
    corner = int(np.argmin(np.linalg.norm(mesh.points - [0.0, 0.0, 0.0], axis=1)))
    assert excess[on_the_line].max() < 0.01
    assert excess[corner] > 0.4


def test_excess_cost_is_symmetric_in_source_and_sink(grid: SurfaceMesh) -> None:
    left, right = _left_to_right(grid)
    forward = fast_marching(grid, left, 1.0)
    backward = fast_marching(grid, right, 1.0)
    assert np.allclose(excess_cost(forward, backward), excess_cost(backward, forward))


def test_all_the_area_drains_to_the_source(grid: SurfaceMesh) -> None:
    cost = fast_marching(grid, np.array([0]), 1.0)
    accumulated = flow_accumulation(grid, cost)
    assert accumulated[0] == pytest.approx(grid.vertex_area.sum())
    assert (accumulated >= grid.vertex_area - 1e-12).all()


def test_drainage_grows_towards_the_source(grid: SurfaceMesh) -> None:
    cost = fast_marching(grid, np.array([0]), 1.0)
    accumulated = flow_accumulation(grid, cost)
    far = cost > 0.9 * cost.max()
    near = (cost > 0) & (cost < 0.2 * cost.max())
    assert accumulated[near].mean() > 10 * accumulated[far].mean()


def test_unrouted_vertices_take_no_part() -> None:
    points = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                       [9.0, 9.0, 0.0], [10.0, 9.0, 0.0], [9.0, 10.0, 0.0]])
    triangles = np.array([[0, 1, 2], [3, 4, 5]], dtype=np.int64)
    mesh = SurfaceMesh(points, triangles)
    cost = fast_marching(mesh, np.array([0]), 1.0)
    accumulated = flow_accumulation(mesh, cost)
    assert accumulated[0] == pytest.approx(mesh.vertex_area[:3].sum())
    assert np.allclose(accumulated[3:], mesh.vertex_area[3:])
