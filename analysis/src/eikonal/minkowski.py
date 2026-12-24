# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Minkowski functionals of the region below a level of the solid fraction, and when its pattern is stable.

    python -m eikonal.minkowski RUN [--loading-time T_L]

RUN is the directory of a run on a flat structured grid. The solid fraction is averaged over each
cell and the average assigned to the cell centre. At each interior corner the field is the mean of
the four adjacent averages, and it is linear on the four triangles that join the corner to the
four cell centres. Across the outer half cells it is constant normal to the boundary, so the field
covers the whole domain. Lengths are in cell widths.

The region below a level has an area, a boundary length inside the domain, parts and holes. Two
cells touching only at a corner are joined if the field at that corner is below the level as well.
A hole is a region at or above the level that does not reach the boundary. With a depth d, only
parts reaching below ``level - d`` and holes reaching ``level + d`` are counted.

The pattern is stable at output k if over the window t_* before it (from the output j closest to
t_k - t_*) the counted parts and holes below LEVEL do not change, and the area and boundary length
below LEVEL and the area below CHANNEL_LEVEL change by less than TOLERANCE, rescaled to a window,
``|X_k - X_j| / X_k * t_* / (t_k - t_j)``. Outputs before ``T + t_*`` are not considered.
t_* = max(T, t_L, 1/k_g) with the ramp time T and the relaxation rate k_g from the run record.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import vtk
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from vtk.util.numpy_support import vtk_to_numpy

from .arrays import ArrayLike, BoolArray, FloatArray, IntArray

LEVEL, CHANNEL_LEVEL, DEPTH = 0.6, 0.5, 0.1
MARGIN = 2
"""Lines of cells left out along each edge, where channels along the boundary close off holes."""
TOLERANCE = 0.005
COLLECTION = "erosion_2d.pvd"
CORNERS = ((0, 0), (0, 1), (1, 1), (1, 0))
"""Row and column offsets of the corners of a square, in order around it."""


def cell_averages(vertex_values: ArrayLike) -> FloatArray:
    """Mean over every cell of the bilinear interpolant of vertex values."""
    v: FloatArray = np.asarray(vertex_values, dtype=float)
    return 0.25 * (v[:-1, :-1] + v[:-1, 1:] + v[1:, 1:] + v[1:, :-1])


def area_and_length(cells: ArrayLike, level: float) -> tuple[float, float]:
    """Area of the region below the level and the length of its boundary inside the domain."""
    shape = np.shape(cells)
    points = _points(cells)
    middles = _middles(points)
    sizes = [np.r_[0.5, np.ones(n - 1), 0.5] for n in shape]
    heights, widths = (s.ravel() for s in np.meshgrid(*sizes, indexing="ij"))
    area = length = 0.0
    for k in range(4):
        first, second = CORNERS[k], CORNERS[(k + 1) % 4]
        values = np.stack([middles.ravel(), _corner(points, first).ravel(), _corner(points, second).ravel()])
        positions = np.stack([np.column_stack([row * heights, column * widths])
                              for row, column in ((0.5, 0.5), first, second)])
        triangle_area, triangle_length = _cut_triangles(values, positions, 0.25 * heights * widths, level)
        area += triangle_area
        length += triangle_length
    return area, length


def label_parts(cells: ArrayLike, level: float, depth: float = 0.0) -> IntArray:
    """Number per cell of its part of the region below the level.

    1, 2, ... for the counted parts, largest first; 0 for parts not reaching ``level - depth``;
    -1 for cells at or above the level.
    """
    points = _points(cells)
    middles = _middles(points)
    at_points, at_middles = _regions(points < level, middles < level)
    counted = _containing(at_points, at_middles, points < level - depth, middles < level - depth)
    return _numbered_by_size(at_points[1:-1, 1:-1], counted)


def label_holes(cells: ArrayLike, level: float, depth: float = 0.0) -> IntArray:
    """Number per cell of its hole in the region below the level.

    1, 2, ... for the counted holes, largest first; 0 for holes not reaching ``level + depth``;
    -1 for the region itself and for regions at or above the level that reach the boundary.
    """
    points = _points(cells)
    middles = _middles(points)
    at_points, at_middles = _regions(points >= level, middles >= level)
    on_edge = np.unique(np.concatenate([at_points[0], at_points[-1], at_points[:, 0], at_points[:, -1]]))
    counted = _containing(at_points, at_middles, points >= level + depth, middles >= level + depth)
    inner = at_points[1:-1, 1:-1]
    return _numbered_by_size(np.where(np.isin(inner, on_edge), -1, inner), np.setdiff1d(counted, on_edge))


def functionals(cells: ArrayLike, level: float, depth: float = 0.0) -> dict[str, float]:
    """Area, boundary length, counted parts and counted holes of the region below the level."""
    area, length = area_and_length(cells, level)
    parts = int(label_parts(cells, level, depth).max(initial=0))
    holes = int(label_holes(cells, level, depth).max(initial=0))
    return {"area": area, "length": length, "parts": parts, "holes": holes}


def measures(phi: ArrayLike) -> dict[str, float]:
    """Functionals below LEVEL and the area below CHANNEL_LEVEL, for the vertex values of phi."""
    cells = cell_averages(phi)[MARGIN:-MARGIN, MARGIN:-MARGIN]
    return {**functionals(cells, LEVEL, DEPTH), "channel_area": area_and_length(cells, CHANNEL_LEVEL)[0]}


def relative_change(now: float, before: float) -> float:
    if now != 0:
        return abs(now - before) / abs(now)
    return 0.0 if before == 0 else float("inf")


def is_stable(times: ArrayLike, table: list[dict[str, float]], k: int, window: float, ramp: float) -> bool:
    """Whether the pattern is stable at output k."""
    t = np.asarray(times, dtype=float)
    if k < 1 or t[k] < ramp + window:
        return False
    j = min(int(np.argmin(np.abs(t - (t[k] - window)))), k - 1)
    counts = {(table[i]["parts"], table[i]["holes"]) for i in range(j, k + 1)}
    scale = window / (t[k] - t[j])
    return len(counts) == 1 and all(relative_change(table[k][x], table[j][x]) * scale < TOLERANCE
                                    for x in ("area", "length", "channel_area"))


def first_stable(times: ArrayLike, table: list[dict[str, float]], window: float, ramp: float) -> int | None:
    """Index of the first output at which the pattern is stable, or None."""
    return next((k for k in range(len(table)) if is_stable(times, table, k, window, ramp)), None)


def record(run: Path) -> dict[str, Any]:
    """Record of a run; a run that failed or holds non-finite values is refused."""
    data: dict[str, Any] = json.loads((run / "record.json").read_text())
    if not (data["ok"] and data["all_finite"]):
        raise RuntimeError(f"{run}: no clean run record")
    return data


def _seconds(value: Any) -> float:
    return float(str(value).rstrip("s"))


def window(parameters: dict[str, Any], loading_time: float = 0.0) -> float:
    """t_* = max(T, t_L, 1/k_g); 1/k_g is left out for k_g = 0."""
    rate = float(parameters.get("ModelParameters.FieldRelaxationRate", 0.0))
    scales = [_seconds(parameters["BoundaryConditions.RampUpTime"]), loading_time]
    return max(scales + ([1.0 / rate] if rate > 0 else []))


def solid_fraction(path: Path) -> FloatArray:
    """Vertex values of phi in a checkpoint, indexed [row along y, column along x]."""
    reader = vtk.vtkXMLImageDataReader()
    reader.SetFileName(str(path))
    reader.Update()
    image = reader.GetOutput()
    nx, ny, _ = image.GetDimensions()
    phi: FloatArray = vtk_to_numpy(image.GetPointData().GetArray("phi")).astype(float).reshape(ny, nx)
    if not np.all(np.isfinite(phi)):
        raise RuntimeError(f"{path}: non-finite solid fraction")
    return phi


def series(run: Path) -> tuple[FloatArray, list[dict[str, float]]]:
    """Times and measures of all checkpoints of a clean run; the last one has to be at the end time."""
    end_time = _seconds(record(run)["parameters"]["TimeLoop.TEnd"])
    entries = re.findall(r'timestep="([^"]+)"[^>]*file="([^"]+)"', (run / COLLECTION).read_text())
    times = np.array([float(t) for t, _ in entries])
    if abs(times[-1] - end_time) > 1e-6 * end_time:
        raise RuntimeError(f"{run}: no checkpoint at the end time")
    return times, [measures(solid_fraction(run / file)) for _, file in entries]


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="python -m eikonal.minkowski",
                                     description="Minkowski functionals of a run and when its pattern is stable.")
    parser.add_argument("run", type=Path, help="run directory with record.json and " + COLLECTION)
    parser.add_argument("--loading-time", type=float, default=0.0, help="t_L in the window t_*")
    args = parser.parse_args(argv)
    parameters = record(args.run)["parameters"]
    t_star = window(parameters, args.loading_time)
    times, table = series(args.run)
    print(f"{'time':>10s} {'area':>10s} {'length':>9s} {'parts':>5s} {'holes':>5s} {'channels':>10s}")
    for t, row in zip(times, table):
        print(f"{t:10.4g} {row['area']:10.1f} {row['length']:9.1f} {row['parts']:5d} {row['holes']:5d} "
              f"{row['channel_area']:10.1f}")
    stable = first_stable(times, table, t_star, _seconds(parameters["BoundaryConditions.RampUpTime"]))
    print(f"t_* = {t_star:g}: " + (f"stable from t = {times[stable]:g}" if stable is not None
                                     else "not stable at any output"))


def _points(cells: ArrayLike) -> FloatArray:
    """Values at the cell centres, with a copy of the outermost cells on the boundary."""
    return np.pad(np.asarray(cells, dtype=float), 1, mode="edge")


def _middles(points: FloatArray) -> FloatArray:
    """Mean of the four corner values of every square between neighbouring points."""
    return 0.25 * (points[:-1, :-1] + points[:-1, 1:] + points[1:, 1:] + points[1:, :-1])


def _corner(array: Any, offset: tuple[int, int]) -> Any:
    """Entries of an array of points at one corner of every square."""
    rows, columns = array.shape
    return array[offset[0]:rows - 1 + offset[0], offset[1]:columns - 1 + offset[1]]


def _cut_triangles(values: FloatArray, positions: FloatArray, triangle_areas: FloatArray,
                   level: float) -> tuple[float, float]:
    """Area below the level and length of the level line in a family of triangles.

    ``values`` holds one row per corner, ``positions`` is indexed [corner, triangle, coordinate].
    In a crossed triangle one corner lies alone on its side of the level; the line cuts the two
    edges leaving it at the fractions s and t of their length and cuts off the fraction s t of the area.
    """
    below = values < level
    corners_below = below.sum(axis=0)
    area = float(triangle_areas[corners_below == 3].sum())
    crossed = np.flatnonzero((corners_below == 1) | (corners_below == 2))
    if crossed.size == 0:
        return area, 0.0
    values, below = values[:, crossed], below[:, crossed]
    positions, triangle_areas = positions[:, crossed], triangle_areas[crossed]
    alone_is_below = corners_below[crossed] == 1
    alone = np.argmax(below == alone_is_below, axis=0)
    second, third = (alone + 1) % 3, (alone + 2) % 3
    triangle = np.arange(crossed.size)
    s = (level - values[alone, triangle]) / (values[second, triangle] - values[alone, triangle])
    t = (level - values[alone, triangle]) / (values[third, triangle] - values[alone, triangle])
    cut_off = s * t * triangle_areas
    area += float(np.where(alone_is_below, cut_off, triangle_areas - cut_off).sum())
    origin = positions[alone, triangle]
    start = origin + s[:, None] * (positions[second, triangle] - origin)
    end = origin + t[:, None] * (positions[third, triangle] - origin)
    return area, float(np.hypot(*(end - start).T).sum())


def _regions(inside_points: BoolArray, inside_middles: BoolArray) -> tuple[IntArray, IntArray]:
    """Region label of every point and square middle; -1 for those not inside.

    Inside points next to each other in a row or a column are connected, and so are an inside
    middle and each inside corner of its square.
    """
    rows, columns = inside_points.shape
    point = np.arange(rows * columns).reshape(rows, columns)
    middle = point.size + np.arange((rows - 1) * (columns - 1)).reshape(rows - 1, columns - 1)
    links = [(point[:, :-1], point[:, 1:], inside_points[:, :-1] & inside_points[:, 1:]),
             (point[:-1, :], point[1:, :], inside_points[:-1, :] & inside_points[1:, :])]
    links += [(middle, _corner(point, c), inside_middles & _corner(inside_points, c)) for c in CORNERS]
    one_end = np.concatenate([a[both] for a, _, both in links])
    other_end = np.concatenate([b[both] for _, b, both in links])
    size = point.size + middle.size
    graph = coo_matrix((np.ones(one_end.size, dtype=bool), (one_end, other_end)), shape=(size, size))
    labels = connected_components(graph, directed=False)[1]
    labels = np.where(np.concatenate([inside_points.ravel(), inside_middles.ravel()]), labels, -1)
    return labels[:point.size].reshape(rows, columns), labels[point.size:].reshape(rows - 1, columns - 1)


def _containing(at_points: IntArray, at_middles: IntArray, flagged_points: BoolArray,
                flagged_middles: BoolArray) -> IntArray:
    """Labels of the regions holding at least one flagged point or middle."""
    labels = np.concatenate([at_points[flagged_points], at_middles[flagged_middles]])
    return np.unique(labels[labels >= 0])


def _numbered_by_size(labels: IntArray, counted: IntArray) -> IntArray:
    """Replace region labels by 1, 2, ... for the counted regions, largest first, and by 0 for the others."""
    in_a_region = labels >= 0
    numbers = np.where(in_a_region, 0, -1)
    if counted.size == 0:
        return numbers
    sizes = np.bincount(labels[in_a_region], minlength=counted.max() + 1)
    largest_first = counted[np.argsort(-sizes[counted], kind="stable")]
    number_of_label = np.zeros(sizes.size, dtype=np.int64)
    number_of_label[largest_first] = np.arange(1, counted.size + 1)
    numbers[in_a_region] = number_of_label[labels[in_a_region]]
    return numbers


if __name__ == "__main__":
    main()
