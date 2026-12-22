# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Score uniform and threshold metrics across geometries and disorder realisations."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .arrays import FloatArray
from .cache import cached_arrays
from .mesh import SurfaceMesh
from .model import slowness, uniform_slowness
from .scenarios import (CARDIAC_SOURCES, COST_INDEX, cap_vertices, channels, checkpoints,
                        corridor, flat_2d_caps, growth_skill, interior_band, nearest_vertices,
                        read_pair, run_dirs, trunk_network)
from .skill import enrichment

COMPLETE_RUN = 41
"""Checkpoints of a run that reached its end time."""

SOURCE_SINK_REGIMES = {"sphere": "sphere", "hyperboloid": "hyperbolic", "torus": "torus",
                       "undulate": "surface1"}
"""Scenario behind each label of a surface with a line source and a line sink."""

CARDIAC_DT = 2.0
"""Time between two checkpoints of the cardiac runs."""

CARDIAC_SNAPSHOTS = [COST_INDEX, 10, 15]
"""Checkpoints of the first cardiac realisation at which the prediction is drawn."""

RESTART_STEPS = [5, 10, 15, 20]
"""Checkpoints from which later growth is predicted."""

GROWTH_SCORES = ("chance", "ap_initial", "ap_refreshed", "adjacent")


def complete(files: list[Path]) -> list[Path]:
    if len(files) < COMPLETE_RUN:
        raise ValueError(f"{files[0].parent}: {len(files)} of {COMPLETE_RUN} checkpoints")
    return files


def corridor_skill(run_dir: Path, name: str) -> tuple[float, float]:
    """Skill of the excess-cost corridor on a run with a discrete source and sink."""
    cost, final = read_pair(complete(checkpoints(run_dir, name)))
    source, sink = cap_vertices(final)
    plain = corridor(cost, source, sink, uniform_slowness(len(cost)))
    threshold = corridor(cost, source, sink, slowness(cost.point_data["g"]))
    band = interior_band(final)
    eroded, area = channels(final), final.vertex_area
    return (enrichment(-plain[band], eroded[band], area[band]),
            enrichment(-threshold[band], eroded[band], area[band]))


def cardiac_skill(run_dir: Path) -> tuple[float, float]:
    """Skill of the trunk network on the cardiac surface, whose sink is distributed."""
    cost, final = read_pair(complete(checkpoints(run_dir, "heart")))
    sources = nearest_vertices(final, CARDIAC_SOURCES)
    plain = trunk_network(cost, sources, uniform_slowness(len(cost)))
    threshold = trunk_network(cost, sources, slowness(cost.point_data["g"]))
    band = ~final.boundary_vertices
    eroded, area = channels(final), final.vertex_area
    return (enrichment(plain[band], eroded[band], area[band]),
            enrichment(threshold[band], eroded[band], area[band]))


def flat_2d_skill(early_dir: Path, run_dir: Path) -> tuple[float, float]:
    """Skill on a flat 2D run, whose early state is written to its own directory."""
    cost = SurfaceMesh.from_vti(checkpoints(early_dir, "early", ".vti")[COST_INDEX])
    final = SurfaceMesh.from_vti(checkpoints(run_dir, "erosion2d", ".vti")[-1])
    source, sink = flat_2d_caps(final)
    plain = corridor(cost, source, sink, uniform_slowness(len(cost)))
    threshold = corridor(cost, source, sink, slowness(cost.point_data["g"]))
    band = interior_band(final)
    eroded, area = channels(final), final.vertex_area
    return (enrichment(-plain[band], eroded[band], area[band]),
            enrichment(-threshold[band], eroded[band], area[band]))


def collect() -> dict[str, FloatArray]:
    """Enrichment per regime as an ``(n_seeds, 2)`` array of (plain, threshold) metric."""
    table: dict[str, FloatArray] = {}
    for label, name in SOURCE_SINK_REGIMES.items():
        table[label] = np.array([corridor_skill(run_dir, name) for run_dir in run_dirs(name)])
    table["flat 2D"] = np.array([flat_2d_skill(early_dir, run_dir) for early_dir, run_dir
                                 in zip(run_dirs("early"), run_dirs("erosion2d"))])
    table["cardiac"] = np.array([cardiac_skill(run_dir) for run_dir in run_dirs("heart")])
    return table


def regime_table(refresh: bool = False) -> dict[str, FloatArray]:
    """Cache enrichment by geometry."""
    return cached_arrays("regime", collect, refresh)


def enrichment_report(table: dict[str, FloatArray]) -> str:
    """Mean enrichment of each geometry for the uniform and the threshold metric, one line each."""
    return "\n".join(f"{label:12s} {values[:, 0].mean():6.2f} {values[:, 1].mean():6.2f}"
                     for label, values in table.items())


def collect_growth() -> dict[str, FloatArray]:
    """Scores of later growth on the cardiac surface as arrays of shape (restarts, realisations)."""
    runs = [growth_skill(run_dir, RESTART_STEPS, CARDIAC_DT) for run_dir in run_dirs("heart")]
    table = {"times": np.array([row.restart_time for row in runs[0]])}
    for score in GROWTH_SCORES:
        table[score] = np.array([[getattr(row, score) for row in run] for run in runs]).T
    return table


def growth_table(refresh: bool = False) -> dict[str, FloatArray]:
    """Cache growth scores by restart time."""
    return cached_arrays("cardiac_growth", collect_growth, refresh)


def collect_drainage() -> dict[str, FloatArray]:
    """Draining area on the first cardiac realisation, solved at each drawn checkpoint."""
    files = checkpoints(run_dirs("heart")[0], "heart")
    sources = nearest_vertices(SurfaceMesh.from_vtu(files[-1]), CARDIAC_SOURCES)
    drainage = {}
    for step in CARDIAC_SNAPSHOTS:
        state = SurfaceMesh.from_vtu(files[step])
        drainage[str(step)] = trunk_network(state, sources, slowness(state.point_data["g"]))
    return drainage


def snapshot_drainage(refresh: bool = False) -> dict[str, FloatArray]:
    """Cache the draining area by checkpoint."""
    return cached_arrays("cardiac_drainage", collect_drainage, refresh)
