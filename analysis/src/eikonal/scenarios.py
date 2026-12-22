# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Locate simulation output and define its inlets, outlets and predictions.

Use pre-erosion checkpoints to keep predictions independent of the channel pattern.
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import NamedTuple

import numpy as np

from .arrays import ArrayLike, BoolArray, FloatArray, IntArray
from .mesh import SurfaceMesh
from .model import slowness
from .routes import excess_cost, flow_accumulation
from .simulate import SCENARIOS
from .skill import average_precision, prevalence
from .solver import fast_marching

RUNS_ENV = "EROSION_RUNS"

COST_INDEX = 1
"""Checkpoint defining the metric: solidity relaxed, erosion not yet under way."""

PHI_THRESHOLD = 0.5
"""Solidity below which a vertex counts as part of a channel."""

CARDIAC_SOURCES = np.array([[-14.6428, 21.1399, 37.5829],
                            [-23.9962, 9.63808, 23.1206]])
"""Coordinates of the two coronary inlets feeding the cardiac surface."""

_STEP = re.compile(r"-(\d+)\.vt[ui]$")


def runs_root() -> Path:
    """Directory holding the run directories."""
    return Path(os.environ[RUNS_ENV])


def run_dirs(scenario: str) -> list[Path]:
    """Run directories of all disorder realisations of a scenario."""
    return [SCENARIOS[scenario].run_dir(runs_root(), seed)
            for seed in range(SCENARIOS[scenario].realisations)]


def checkpoints(run_dir: Path | str, name: str, suffix: str = ".vtu") -> list[Path]:
    """Checkpoint files of one run, ordered by the step number in their name."""
    files = sorted(Path(run_dir).glob(f"{name}-*{suffix}"),
                   key=lambda p: int(_step_number(p)))
    if not files:
        raise FileNotFoundError(f"no {name}-*{suffix} under {run_dir}")
    return files


def _step_number(path: Path) -> str:
    match = _STEP.search(path.name)
    if match is None:
        raise ValueError(f"{path.name}: no -<step> number in the file name")
    return match.group(1)


def read_pair(files: list[Path]) -> tuple[SurfaceMesh, SurfaceMesh]:
    """The mesh the metric is read from, and the final eroded state it is judged against."""
    read = SurfaceMesh.from_vtu if files[0].suffix == ".vtu" else SurfaceMesh.from_vti
    return read(files[COST_INDEX]), read(files[-1])


def cap_vertices(mesh: SurfaceMesh, axis: int = 1,
                 height: float = 0.025) -> tuple[IntArray, IntArray]:
    """Vertices within height of each end of the given coordinate axis."""
    coord = mesh.points[:, axis]
    lo, hi = coord.min(), coord.max()
    return (np.where(coord < lo + height)[0], np.where(coord > hi - height)[0])


def flat_2d_caps(mesh: SurfaceMesh, inflow_half: float = 0.05,
                 outflow_half: float = 5.0) -> tuple[IntArray, IntArray]:
    """Bottom-centre source and top line sink on the flat domain."""
    x, y = mesh.points[:, 0], mesh.points[:, 1]
    lo, hi = y.min(), y.max()
    src = np.where((y < lo + 1e-6) & (np.abs(x) <= inflow_half + 1e-9))[0]
    snk = np.where((y > hi - 1e-6) & (np.abs(x) < outflow_half))[0]
    return src, snk


def interior_band(mesh: SurfaceMesh, axis: int = 1, margin: float = 0.1) -> BoolArray:
    """Exclude inlet and outlet margins, where geometry alone fixes the routes."""
    coord = mesh.points[:, axis]
    lo, hi = coord.min(), coord.max()
    span = hi - lo
    return np.asarray((coord > lo + margin * span) & (coord < hi - margin * span))


def nearest_vertices(mesh: SurfaceMesh, points: ArrayLike) -> IntArray:
    return np.array([int(np.argmin(np.linalg.norm(mesh.points - p, axis=1)))
                     for p in np.atleast_2d(points)], dtype=np.int64)


def channels(mesh: SurfaceMesh, threshold: float = PHI_THRESHOLD) -> BoolArray:
    return np.asarray(mesh.point_data["phi"] < threshold)


def corridor(mesh: SurfaceMesh, sources: IntArray, sinks: IntArray,
             slowness: FloatArray) -> FloatArray:
    """Source-to-sink excess cost; low values predict channels."""
    return excess_cost(fast_marching(mesh, sources, slowness),
                       fast_marching(mesh, sinks, slowness))


def trunk_network(mesh: SurfaceMesh, sources: IntArray, slowness: FloatArray) -> FloatArray:
    """log10 of accumulated drainage area; high values predict channels."""
    return np.log10(flow_accumulation(mesh, fast_marching(mesh, sources, slowness)))


def adjacent(mesh: SurfaceMesh, members: BoolArray) -> BoolArray:
    """Vertices joined by a mesh edge to a member, without the members themselves."""
    edges = mesh.edges
    touching = members[edges[:, 0]] | members[edges[:, 1]]
    near = np.zeros(len(members), dtype=bool)
    near[edges[touching].ravel()] = True
    return np.asarray(near & ~members)


class GrowthSkill(NamedTuple):
    """Scores of the predictions of the channels that form after a restart time."""

    restart_time: float
    chance: float
    ap_initial: float
    ap_refreshed: float
    adjacent: float


def growth_skill(run_dir: Path | str, restart_steps: list[int], dt: float,
                 threshold: float = PHI_THRESHOLD) -> list[GrowthSkill]:
    """Score predictions of later growth made from the initial and from the current state.

    At each restart, exclude existing channels and use final channels as the
    target. The reference is the area fraction of the vertices adjacent to the
    existing channels that becomes a channel. dt is the interval between checkpoints.
    """
    files = checkpoints(run_dir, "heart")
    final = SurfaceMesh.from_vtu(files[-1])
    area = final.vertex_area
    interior = ~final.boundary_vertices
    sources = nearest_vertices(final, CARDIAC_SOURCES)
    eroded_at_end = channels(final, threshold)

    initial = SurfaceMesh.from_vtu(files[COST_INDEX])
    initial_prediction = trunk_network(initial, sources, slowness(initial.point_data["g"]))

    rows = []
    for step in restart_steps:
        state = SurfaceMesh.from_vtu(files[step])
        eroded_now = channels(state, threshold)
        virgin = interior & ~eroded_now
        target = virgin & eroded_at_end
        refreshed = trunk_network(state, sources, slowness(state.point_data["g"]))
        ring = adjacent(final, eroded_now) & interior
        y, w = target[virgin], area[virgin]
        rows.append(GrowthSkill(
            restart_time=step * dt,
            chance=prevalence(y, w),
            ap_initial=average_precision(initial_prediction[virgin], y, w),
            ap_refreshed=average_precision(refreshed[virgin], y, w),
            adjacent=float(area[ring & eroded_at_end].sum() / area[ring].sum())))
    return rows
