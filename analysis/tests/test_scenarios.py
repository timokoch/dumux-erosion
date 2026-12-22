# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import numpy as np
import pytest

from conftest import grid_mesh, write_vtu
from eikonal.arrays import FloatArray
from eikonal.mesh import SurfaceMesh
from eikonal.model import uniform_slowness
from eikonal.scenarios import (CARDIAC_SOURCES, COST_INDEX, adjacent, cap_vertices, channels,
                               checkpoints, corridor, flat_2d_caps, growth_skill,
                               interior_band, nearest_vertices, read_pair, run_dirs, runs_root,
                               trunk_network)


def _fake_run(directory: Path, name: str, n_steps: int, mesh: SurfaceMesh,
              phi: Sequence[FloatArray]) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    for step in range(n_steps):
        write_vtu(directory / f"{name}-{step:05d}.vtu", mesh.points, mesh.triangles,
                  {"phi": phi[step], "g": 0.9 - 0.1 * phi[step]})
    return directory


def test_checkpoints_are_ordered_by_step_not_by_name(tmp_path: Path) -> None:
    mesh = grid_mesh(n=1)
    for step in (1, 2, 10):
        write_vtu(tmp_path / f"run-{step}.vtu", mesh.points, mesh.triangles, {})
    assert [p.name for p in checkpoints(tmp_path, "run")] == \
        ["run-1.vtu", "run-2.vtu", "run-10.vtu"]


def test_checkpoints_complains_about_an_empty_run(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="run-"):
        checkpoints(tmp_path, "run")


def test_runs_root_follows_the_environment(tmp_path: Path,
                                           monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("EROSION_RUNS", str(tmp_path))
    assert runs_root() == tmp_path


def test_a_run_is_read_as_its_early_and_its_last_checkpoint(tmp_path: Path) -> None:
    mesh = grid_mesh(n=3)
    phi = [np.full(len(mesh.points), 1.0 - 0.1 * k) for k in range(4)]
    _fake_run(tmp_path, "run", 4, mesh, phi)
    cost, final = read_pair(checkpoints(tmp_path, "run"))
    assert np.allclose(cost.point_data["phi"], phi[COST_INDEX])
    assert np.allclose(final.point_data["phi"], phi[-1])


def test_caps_sit_at_the_two_ends_of_the_flow_axis() -> None:
    mesh = grid_mesh(n=8)
    inlet, outlet = cap_vertices(mesh, axis=1, height=0.05)
    y = mesh.points[:, 1]
    assert np.allclose(y[inlet], y.min())
    assert np.allclose(y[outlet], y.max())
    assert set(inlet).isdisjoint(outlet)


def test_flat_2d_caps_are_a_point_inlet_and_a_wide_outlet() -> None:
    mesh = grid_mesh(n=20, size=2.0)
    mesh.points[:, 0] -= 1.0
    inlet, outlet = flat_2d_caps(mesh)
    assert len(inlet) < len(outlet)
    assert np.abs(mesh.points[inlet, 0]).max() <= 0.05 + 1e-9
    assert np.allclose(mesh.points[inlet, 1], mesh.points[:, 1].min())
    assert np.allclose(mesh.points[outlet, 1], mesh.points[:, 1].max())


def test_the_interior_band_leaves_the_caps_out() -> None:
    mesh = grid_mesh(n=10)
    band = interior_band(mesh, axis=1, margin=0.2)
    y = mesh.points[:, 1]
    assert band.sum() > 0
    assert y[band].min() > 0.2
    assert y[band].max() < 0.8


def test_nearest_vertices_finds_the_closest_point() -> None:
    mesh = grid_mesh(n=4)
    wanted = np.array([[0.24, 0.26, 0.0], [1.0, 1.0, 0.0]])
    found = nearest_vertices(mesh, wanted)
    assert np.allclose(mesh.points[found[0]], [0.25, 0.25, 0.0])
    assert np.allclose(mesh.points[found[1]], [1.0, 1.0, 0.0])


def test_channels_are_the_vertices_below_the_solidity_threshold() -> None:
    mesh = grid_mesh(n=2)
    mesh.point_data["phi"] = np.linspace(0.0, 1.0, len(mesh.points), dtype=np.float64)
    assert np.array_equal(channels(mesh), mesh.point_data["phi"] < 0.5)


def test_the_corridor_is_cheapest_on_the_line_between_inlet_and_outlet() -> None:
    mesh = grid_mesh(n=16)
    inlet = nearest_vertices(mesh, np.array([[0.0, 0.5, 0.0]]))
    outlet = nearest_vertices(mesh, np.array([[1.0, 0.5, 0.0]]))
    cost = corridor(mesh, inlet, outlet, uniform_slowness(len(mesh.points)))
    on_the_line = np.abs(mesh.points[:, 1] - 0.5) < 1e-9
    assert cost.min() == pytest.approx(0.0)
    assert cost[on_the_line].max() < 0.01
    assert cost[~on_the_line].max() > 0.4


def test_the_trunk_network_is_largest_at_the_source() -> None:
    mesh = grid_mesh(n=12)
    source = nearest_vertices(mesh, np.array([[0.5, 0.5, 0.0]]))
    drainage = trunk_network(mesh, source, uniform_slowness(len(mesh.points)))
    assert np.isfinite(drainage).all()
    assert int(np.argmax(drainage)) == int(source[0])


def test_adjacent_vertices_are_the_neighbours_outside_the_set() -> None:
    mesh = grid_mesh(n=6)
    inside = int(nearest_vertices(mesh, np.array([[0.5, 0.5, 0.0]]))[0])
    members = np.zeros(len(mesh.points), dtype=bool)
    members[inside] = True
    assert set(np.flatnonzero(adjacent(mesh, members))) == set(mesh.neighbours[inside])


def test_an_empty_or_a_full_set_has_no_adjacent_vertices() -> None:
    mesh = grid_mesh(n=4)
    assert not adjacent(mesh, np.zeros(len(mesh.points), dtype=bool)).any()
    assert not adjacent(mesh, np.ones(len(mesh.points), dtype=bool)).any()


def test_growth_skill_scores_only_what_has_not_eroded_yet(tmp_path: Path) -> None:
    mesh = grid_mesh(n=24)
    n_steps, stop = 22, 0.8
    x = mesh.points[:, 0]
    phi = [np.where(x < min(step / n_steps, stop), 0.0, 1.0) for step in range(n_steps)]
    run = _fake_run(tmp_path / "heart_seed0", "heart", n_steps, mesh, phi)

    rows = growth_skill(run, [5, 10], dt=1.0)
    assert [r.restart_time for r in rows] == [5.0, 10.0]
    for row in rows:
        assert 0.0 < row.chance < 1.0
        for ap in (row.ap_initial, row.ap_refreshed):
            assert 0.0 <= ap <= 1.0
    assert rows[0].chance > rows[1].chance


def test_the_chance_level_of_later_growth_is_its_area_fraction(tmp_path: Path) -> None:
    mesh = grid_mesh(n=24)
    x = mesh.points[:, 0]
    phi = [np.where(x < min(step / 22, 0.8), 0.0, 1.0) for step in range(22)]
    run = _fake_run(tmp_path / "heart_seed0", "heart", 22, mesh, phi)
    row = growth_skill(run, [5], dt=1.0)[0]
    state, area, interior = phi[5], mesh.vertex_area, ~mesh.boundary_vertices
    virgin = interior & (state >= 0.5)
    later = virgin & (phi[-1] < 0.5)
    assert row.chance == pytest.approx(area[later].sum() / area[virgin].sum(), rel=1e-12)


def test_the_adjacent_score_is_the_part_of_the_first_ring_that_erodes(tmp_path: Path) -> None:
    n = 24
    mesh = grid_mesh(n=n)
    x, y = mesh.points[:, 0], mesh.points[:, 1]
    front = np.where(x < 0.24, 0.0, 1.0)
    lower_half_erodes = np.where((x < 0.24) | ((x < 0.6) & (y < 0.49)), 0.0, 1.0)
    run = _fake_run(tmp_path / "heart_seed0", "heart", 4, mesh,
                    [np.ones_like(x), np.ones_like(x), front, lower_half_erodes])
    row = growth_skill(run, [2], dt=1.0)[0]
    # the ring is one column of interior vertices of equal area, of which rows 1 to 11 erode
    assert row.adjacent == pytest.approx(11 / (n - 1), rel=1e-12)


def test_a_restart_beyond_the_run_is_an_error(tmp_path: Path) -> None:
    mesh = grid_mesh(n=8)
    phi = [np.ones(len(mesh.points))] * 4
    run = _fake_run(tmp_path / "heart_seed0", "heart", 4, mesh, phi)
    with pytest.raises(IndexError):
        growth_skill(run, [50], dt=1.0)


def test_run_directories_follow_the_scenario_table(tmp_path: Path,
                                                   monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("EROSION_RUNS", str(tmp_path))
    assert run_dirs("torus") == [tmp_path / "torus", *(tmp_path / f"torus_seed{s}"
                                                       for s in (1, 2, 3))]
    assert run_dirs("heart")[0] == tmp_path / "heart_seed0"


def test_the_cardiac_sources_are_two_distinct_points() -> None:
    assert CARDIAC_SOURCES.shape == (2, 3)
    assert not np.allclose(CARDIAC_SOURCES[0], CARDIAC_SOURCES[1])
