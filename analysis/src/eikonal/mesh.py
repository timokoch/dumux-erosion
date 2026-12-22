# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Read .vtu and .vti vertex fields into a triangulated surface mesh."""

from __future__ import annotations

from functools import cached_property
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from .arrays import ArrayLike, BoolArray, FloatArray, IntArray


class SurfaceMesh:
    """Surface with points (n, 3), triangles (m, 3), and named vertex fields.

    Derived geometry and topology are cached on first use.
    """

    def __init__(self, points: ArrayLike, triangles: ArrayLike,
                 point_data: Mapping[str, ArrayLike] | None = None) -> None:
        self.points = np.asarray(points, dtype=float)
        self.triangles = np.asarray(triangles, dtype=np.int64)
        self.point_data: dict[str, FloatArray] = {
            k: np.asarray(v, dtype=float) for k, v in (point_data or {}).items()}
        if self.points.ndim != 2 or self.points.shape[1] != 3:
            raise ValueError(f"points must be (n, 3), got {self.points.shape}")
        if self.triangles.ndim != 2 or self.triangles.shape[1] != 3:
            raise ValueError(f"triangles must be (n, 3), got {self.triangles.shape}")

    def __len__(self) -> int:
        return len(self.points)


    @classmethod
    def from_vtu(cls, path: Path | str) -> SurfaceMesh:
        reader = vtk.vtkXMLUnstructuredGridReader()
        reader.SetFileName(str(path))
        reader.Update()
        grid = reader.GetOutput()

        points = vtk_to_numpy(grid.GetPoints().GetData())
        cells = vtk_to_numpy(grid.GetCells().GetConnectivityArray())
        sizes = np.diff(vtk_to_numpy(grid.GetCells().GetOffsetsArray()))
        if not np.all(sizes == 3):
            raise ValueError(f"{path}: expected a pure triangle mesh, got sizes {set(sizes)}")
        return cls(points, cells.reshape(-1, 3), _point_data(grid.GetPointData()))

    @classmethod
    def from_vti(cls, path: Path | str) -> SurfaceMesh:
        """Triangulate flat image data by splitting each cell along the same diagonal.

        The fixed diagonal introduces a small directional bias in route costs.
        """
        reader = vtk.vtkXMLImageDataReader()
        reader.SetFileName(str(path))
        reader.Update()
        img = reader.GetOutput()

        nx, ny, nz = img.GetDimensions()
        if nz not in (0, 1):
            raise ValueError(f"{path}: expected a 2D image, got dimensions {(nx, ny, nz)}")
        ox, oy, _ = img.GetOrigin()
        dx, dy, _ = img.GetSpacing()

        ix, iy = np.meshgrid(np.arange(nx), np.arange(ny), indexing="xy")
        points = np.column_stack([ox + ix.ravel() * dx,
                                  oy + iy.ravel() * dy,
                                  np.zeros(nx * ny)])

        idx = np.arange(nx * ny).reshape(ny, nx)
        lower_left = idx[:-1, :-1].ravel()
        lower_right = idx[:-1, 1:].ravel()
        upper_right = idx[1:, 1:].ravel()
        upper_left = idx[1:, :-1].ravel()
        triangles = np.vstack([np.column_stack([lower_left, lower_right, upper_right]),
                               np.column_stack([lower_left, upper_right, upper_left])])
        return cls(points, triangles, _point_data(img.GetPointData()))


    @cached_property
    def _triangle_cross(self) -> FloatArray:
        p0, p1, p2 = (self.points[self.triangles[:, i]] for i in range(3))
        return np.asarray(np.cross(p1 - p0, p2 - p0), dtype=float)

    @cached_property
    def tri_area(self) -> FloatArray:
        return np.asarray(0.5 * np.linalg.norm(self._triangle_cross, axis=1))

    @cached_property
    def tri_normal(self) -> FloatArray:
        """Unit normal of each triangle, oriented by the vertex ordering."""
        cross = self._triangle_cross
        return np.asarray(cross / np.maximum(np.linalg.norm(cross, axis=1), 1e-300)[:, None])

    @cached_property
    def vertex_area(self) -> FloatArray:
        """Barycentric area weights: one third of each incident triangle."""
        area = np.zeros(len(self.points))
        np.add.at(area, self.triangles.ravel(), np.repeat(self.tri_area, 3) / 3.0)
        return area


    @cached_property
    def edges(self) -> IntArray:
        """Unique mesh edges as sorted ``(n_edges, 2)`` vertex index pairs."""
        e = np.vstack([self.triangles[:, [0, 1]],
                       self.triangles[:, [1, 2]],
                       self.triangles[:, [2, 0]]])
        return np.unique(np.sort(e, axis=1), axis=0)

    @cached_property
    def _vertex_triangles(self) -> tuple[IntArray, IntArray]:
        """Triangles incident to each vertex, in compressed (start, values) form."""
        corner_triangle = np.repeat(np.arange(len(self.triangles)), 3)
        corners = self.triangles.ravel()
        order = np.argsort(corners, kind="stable")
        counts = np.bincount(corners, minlength=len(self.points))
        start = np.concatenate([[0], np.cumsum(counts)])
        return start, corner_triangle[order]

    def triangles_at(self, vertex: int) -> IntArray:
        start, values = self._vertex_triangles
        return values[start[vertex]:start[vertex + 1]]

    @cached_property
    def neighbours(self) -> list[list[int]]:
        nbr: list[list[int]] = [[] for _ in range(len(self.points))]
        for a, b in self.edges:
            nbr[a].append(int(b))
            nbr[b].append(int(a))
        return nbr

    @cached_property
    def boundary_vertices(self) -> BoolArray:
        """Vertices on edges belonging to exactly one triangle."""
        e = np.vstack([self.triangles[:, [0, 1]],
                       self.triangles[:, [1, 2]],
                       self.triangles[:, [2, 0]]])
        uniq, counts = np.unique(np.sort(e, axis=1), axis=0, return_counts=True)
        mask = np.zeros(len(self.points), dtype=bool)
        mask[np.unique(uniq[counts == 1])] = True
        return mask


def _point_data(point_data: Any) -> dict[str, FloatArray]:
    return {point_data.GetArrayName(i): vtk_to_numpy(point_data.GetArray(i))
            for i in range(point_data.GetNumberOfArrays())}
