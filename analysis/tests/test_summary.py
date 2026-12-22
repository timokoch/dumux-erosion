# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import numpy as np
import pytest

from conftest import grid_mesh, write_vtu
from eikonal.arrays import FloatArray
from eikonal.figure import SURFACES
from eikonal.simulate import SCENARIOS
from eikonal.summary import (CARDIAC_DT, CARDIAC_SNAPSHOTS, COMPLETE_RUN, GROWTH_SCORES,
                             RESTART_STEPS, SOURCE_SINK_REGIMES, collect_growth, complete,
                             enrichment_report)
from eikonal.thumbnails import SHAPES, VIEWS


def test_every_bar_in_the_figure_has_a_score_and_a_thumbnail() -> None:
    assert set(SURFACES) <= set(SOURCE_SINK_REGIMES) | {"cardiac"}
    assert set(SHAPES) | {"undulate"} == set(SURFACES)
    assert set(VIEWS) == set(SHAPES)


def test_every_scored_geometry_has_a_scenario() -> None:
    assert set(SOURCE_SINK_REGIMES.values()) | set(SHAPES.values()) <= set(SCENARIOS)


def test_drawn_predictions_and_restarts_lie_within_a_complete_cardiac_run() -> None:
    assert max(CARDIAC_SNAPSHOTS + RESTART_STEPS) < COMPLETE_RUN - 1
    end_time = float(SCENARIOS["heart"].parameters["TimeLoop.TEnd"].rstrip("s"))
    assert (COMPLETE_RUN - 1) * CARDIAC_DT == end_time


def test_a_run_cut_short_is_refused(tmp_path: Path) -> None:
    files = [tmp_path / f"sphere-{step:05d}.vtu" for step in range(COMPLETE_RUN)]
    assert complete(files) == files
    with pytest.raises(ValueError, match="40 of 41"):
        complete(files[:-1])


def test_the_report_lists_the_mean_of_each_metric_per_geometry() -> None:
    table = {"sphere": np.array([[1.0, 7.0], [2.0, 9.0]]), "torus": np.array([[5.5, 8.5]])}
    assert enrichment_report(table).split("\n") == ["sphere         1.50   8.00",
                                                    "torus          5.50   8.50"]


def _fake_cardiac_runs(root: Path, phi: Sequence[FloatArray]) -> None:
    mesh = grid_mesh(n=24)
    for seed in range(SCENARIOS["heart"].realisations):
        directory = root / f"heart_seed{seed}"
        directory.mkdir()
        for step, field in enumerate(phi):
            write_vtu(directory / f"heart-{step:05d}.vtu", mesh.points, mesh.triangles,
                      {"phi": field, "g": 0.9 - 0.1 * field})


def test_growth_scores_are_tabulated_by_restart_and_realisation(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("EROSION_RUNS", str(tmp_path))
    x = grid_mesh(n=24).points[:, 0]
    _fake_cardiac_runs(tmp_path, [np.where(x < min(step / 28, 0.9), 0.0, 1.0)
                                  for step in range(26)])
    table = collect_growth()
    assert table["times"].tolist() == [step * CARDIAC_DT for step in RESTART_STEPS]
    for score in GROWTH_SCORES:
        assert table[score].shape == (len(RESTART_STEPS), SCENARIOS["heart"].realisations)
        assert np.allclose(table[score], table[score][:, :1])
    assert (np.diff(table["chance"][:, 0]) < 0).all()
