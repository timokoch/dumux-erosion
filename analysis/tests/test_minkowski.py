# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Minkowski functionals on fields where they are known exactly, and the stability criterion on known series."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from conftest import write_vti
from eikonal import minkowski as mk
from eikonal.arrays import FloatArray


def centres(rows: int, columns: int) -> tuple[FloatArray, FloatArray]:
    """Coordinates y, x of the cell centres of the domain [0, rows] x [0, columns]."""
    y, x = np.mgrid[:rows, :columns] + 0.5
    return y, x


def triangulation_euler_number(cells: FloatArray, level: float) -> int:
    """Vertices minus edges plus triangles of the triangulation below the level."""
    points = mk._points(cells)
    p, m = points < level, mk._middles(points) < level
    edges = (np.count_nonzero(p[:, :-1] & p[:, 1:]) + np.count_nonzero(p[:-1, :] & p[1:, :])
             + sum(np.count_nonzero(m & mk._corner(p, c)) for c in mk.CORNERS))
    triangles = sum(np.count_nonzero(m & mk._corner(p, mk.CORNERS[i]) & mk._corner(p, mk.CORNERS[(i + 1) % 4]))
                    for i in range(4))
    return int(np.count_nonzero(p) + np.count_nonzero(m) - edges + triangles)


def test_cell_averages_are_exact_for_a_bilinear_field() -> None:
    y, x = np.mgrid[:5, :7].astype(float)
    averages = mk.cell_averages(2.0 * x * y + x - 3.0 * y)
    centre_y, centre_x = y[:-1, :-1] + 0.5, x[:-1, :-1] + 0.5
    assert np.allclose(averages, 2.0 * centre_x * centre_y + centre_x - 3.0 * centre_y, rtol=0, atol=1e-13)


def test_half_plane_along_the_grid() -> None:
    _, x = centres(9, 11)
    assert mk.area_and_length(x, 3.3) == pytest.approx((3.3 * 9, 9.0), rel=1e-13)
    assert mk.functionals(x, 3.3) == pytest.approx({"area": 3.3 * 9, "length": 9.0, "parts": 1, "holes": 0})


def test_oblique_half_plane_with_the_half_cells_at_the_edge() -> None:
    y, x = centres(21, 21)
    for level in (4.0, 7.3, 11.61):
        area, length = mk.area_and_length(x + y, level)
        assert area == pytest.approx(0.5 * level**2 - 0.25, rel=1e-12)
        assert length == pytest.approx(np.sqrt(2.0) * (level - 1.0) + 1.0, rel=1e-12)


def test_empty_region_and_a_region_that_covers_every_cell() -> None:
    _, x = centres(6, 7)
    assert mk.functionals(x, -1.0) == {"area": 0.0, "length": 0.0, "parts": 0, "holes": 0}
    assert mk.functionals(x, 100.0) == {"area": 42.0, "length": 0.0, "parts": 1, "holes": 0}


def test_disc_converges_to_its_area_and_circumference() -> None:
    y, x = centres(161, 161)
    area, length = mk.area_and_length(np.hypot(x - 80.3, y - 79.6), 50.0)
    assert abs(area / (np.pi * 50.0**2) - 1.0) < 1e-3
    assert abs(length / (2.0 * np.pi * 50.0) - 1.0) < 1e-3


def test_ring_has_one_hole_and_two_discs_two_parts() -> None:
    y, x = centres(81, 121)
    ring = mk.functionals(np.abs(np.hypot(x - 40.2, y - 40.1) - 20.0), 5.0)
    assert (ring["parts"], ring["holes"]) == (1, 1)
    discs = mk.functionals(np.minimum(np.hypot(x - 30.0, y - 40.0), np.hypot(x - 90.0, y - 40.0)), 12.0)
    assert (discs["parts"], discs["holes"]) == (2, 0)
    assert abs(discs["area"] / (2.0 * np.pi * 144.0) - 1.0) < 5e-3


def test_region_between_the_set_and_the_boundary_is_not_a_hole() -> None:
    y, x = centres(31, 31)
    arc = mk.functionals(np.abs(np.hypot(x, y) - 15.0), 3.0)
    assert (arc["parts"], arc["holes"]) == (1, 0)


def test_cells_touching_at_a_corner_are_joined_by_the_value_there() -> None:
    cells = np.array([[0.0, 1.0], [1.0, 0.0]])
    assert mk.functionals(cells, 0.6)["parts"] == 1
    assert mk.functionals(cells, 0.4)["parts"] == 2


def test_euler_number_equals_the_count_of_the_triangulation() -> None:
    rng = np.random.default_rng(3)
    for _ in range(25):
        cells = rng.random((24, 31))
        for level in (0.3, 0.5, 0.7):
            counts = mk.functionals(cells, level)
            assert counts["parts"] - counts["holes"] == triangulation_euler_number(cells, level)


def test_depth_leaves_out_shallow_parts_and_shallow_holes() -> None:
    y, x = centres(61, 61)
    cells = np.full(x.shape, 0.8)
    cells[np.hypot(x - 15, y - 15) < 6] = 0.1
    cells[np.hypot(x - 45, y - 45) < 6] = 0.45
    assert mk.functionals(cells, 0.5)["parts"] == 2 and mk.functionals(cells, 0.5, 0.2)["parts"] == 1
    ring = np.full(x.shape, 0.8)
    ring[np.hypot(x - 30, y - 30) < 20] = 0.1
    ring[np.hypot(x - 30, y - 30) < 5] = 0.55
    assert mk.functionals(ring, 0.5)["holes"] == 1 and mk.functionals(ring, 0.5, 0.2)["holes"] == 0
    ring[np.hypot(x - 30, y - 30) < 5] = 0.8
    assert mk.functionals(ring, 0.5, 0.2)["holes"] == 1


def test_labels_number_the_counted_parts_and_holes_by_size() -> None:
    y, x = centres(81, 81)
    cells = np.full(x.shape, 0.8)
    large = np.hypot(x - 30, y - 30) < 20
    cells[large] = 0.1
    cells[np.hypot(x - 30, y - 30) < 5] = 0.8
    cells[np.hypot(x - 68, y - 68) < 6] = 0.2
    cells[np.hypot(x - 68, y - 20) < 3] = 0.55
    parts = mk.label_parts(cells, 0.6, 0.1)
    assert parts.max() == 2 and np.all(parts[large & (cells < 0.6)] == 1) and parts[68, 68] == 2
    assert parts[20, 68] == 0 and parts[0, 0] == -1
    holes = mk.label_holes(cells, 0.6, 0.1)
    assert holes.max() == 1 and holes[30, 30] == 1 and holes[0, 0] == -1 and holes[30, 15] == -1


def test_functionals_do_not_change_when_the_field_is_mirrored_or_turned() -> None:
    cells = np.random.default_rng(5).random((20, 20))
    reference = mk.functionals(cells, 0.45, 0.05)
    for other in (cells[::-1], cells[:, ::-1], cells.T, np.rot90(cells)):
        assert mk.functionals(other, 0.45, 0.05) == pytest.approx(reference, rel=1e-12)


def rows(area: list[float], parts: list[int] | None = None) -> list[dict[str, float]]:
    counts = parts or [1] * len(area)
    return [{"area": a, "length": a, "parts": p, "holes": 0, "channel_area": a} for a, p in zip(area, counts)]


def test_stable_one_window_after_the_area_stops_growing() -> None:
    times = np.arange(0.0, 200.0, 10.0)
    k = mk.first_stable(times, rows([min(t, 60.0) + 1.0 for t in times]), window=20.0, ramp=10.0)
    assert k is not None and times[k] == 80.0


def test_not_before_the_ramp_and_one_window() -> None:
    times = np.arange(0.0, 200.0, 10.0)
    k = mk.first_stable(times, rows([1.0] * len(times)), window=20.0, ramp=50.0)
    assert k is not None and times[k] == 70.0


def test_a_change_of_the_parts_inside_the_window_delays_it() -> None:
    times = np.arange(0.0, 200.0, 10.0)
    k = mk.first_stable(times, rows([5.0] * 20), window=20.0, ramp=10.0)
    assert k is not None and times[k] == 30.0
    parts = [1] * 20
    parts[2] = 2
    k = mk.first_stable(times, rows([5.0] * 20, parts), window=20.0, ramp=10.0)
    assert k is not None and times[k] == 50.0


def test_slow_growth_of_one_measure_prevents_it() -> None:
    times = np.arange(0.0, 400.0, 10.0)
    table = rows([5.0] * 40)
    for t, row in zip(times, table):
        row["length"] = 100.0 + 0.05 * t
    assert mk.first_stable(times, table, window=100.0, ramp=10.0) is None


def test_a_late_change_ends_the_stable_state_for_one_window() -> None:
    times = np.arange(0.0, 200.0, 10.0)
    table = rows([5.0] * 15 + [6.0] * 5)
    k = mk.first_stable(times, table, window=20.0, ramp=10.0)
    assert k is not None and times[k] == 30.0
    stable = [mk.is_stable(times, table, i, window=20.0, ramp=10.0) for i in range(20)]
    assert stable == [False] * 3 + [True] * 12 + [False] * 2 + [True] * 3


def test_window_from_the_record() -> None:
    parameters = {"BoundaryConditions.RampUpTime": "10.0s", "ModelParameters.FieldRelaxationRate": 0.01}
    assert mk.window(parameters) == 100.0
    assert mk.window(parameters, loading_time=836.3) == 836.3
    assert mk.window({**parameters, "ModelParameters.FieldRelaxationRate": 0.0}) == 10.0


def write_run(run: Path, fields: list[FloatArray], times: list[float], ok: bool = True) -> Path:
    run.mkdir()
    entries = []
    for k, (phi, t) in enumerate(zip(fields, times)):
        name = f"erosion_2d-{k:05d}.vti"
        write_vti(run / name, phi.shape[1], phi.shape[0], {"phi": phi, "g": phi})
        entries.append(f'<DataSet timestep="{t}" group="" part="0" name="" file="{name}"/>')
    (run / mk.COLLECTION).write_text('<VTKFile type="Collection"><Collection>' + "".join(entries)
                                     + "</Collection></VTKFile>")
    parameters = {"TimeLoop.TEnd": f"{times[-1]}s", "BoundaryConditions.RampUpTime": "10.0s",
                  "ModelParameters.FieldRelaxationRate": 0.0}
    (run / "record.json").write_text(json.dumps({"ok": ok, "all_finite": True, "parameters": parameters}))
    return run


def test_series_of_a_growing_disc_that_stops(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    y, x = np.mgrid[:41, :41].astype(float)
    distance = np.hypot(x - 20.0, y - 20.0)
    times = [0.0, 10.0, 20.0, 30.0, 40.0, 50.0]
    radii = [0.0, 4.0, 8.0, 10.0, 10.0, 10.0]
    run = write_run(tmp_path / "run", [np.where(distance < r, 0.2, 0.8) for r in radii], times)
    measured, table = mk.series(run)
    assert np.array_equal(measured, times)
    assert [row["parts"] for row in table] == [0, 1, 1, 1, 1, 1]
    assert table[-1]["area"] == pytest.approx(np.pi * 10.0**2, rel=0.05)
    mk.main([str(run)])
    assert capsys.readouterr().out.splitlines()[-1] == "t_* = 10: stable from t = 40"


def test_a_failed_run_is_refused(tmp_path: Path) -> None:
    run = write_run(tmp_path / "run", [np.full((5, 5), 0.8)] * 2, [0.0, 10.0], ok=False)
    with pytest.raises(RuntimeError, match="no clean run record"):
        mk.series(run)
