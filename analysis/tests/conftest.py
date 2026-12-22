# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic meshes and VTK fixtures."""

from __future__ import annotations

from pathlib import Path
from typing import Mapping

import numpy as np
import pytest
import vtk
from vtk.util.numpy_support import numpy_to_vtk

from eikonal.arrays import ArrayLike, FloatArray
from eikonal.mesh import SurfaceMesh


def grid_mesh(n: int = 8, size: float = 1.0) -> SurfaceMesh:
    """A ``size`` by ``size`` square in the z = 0 plane, cut into ``2 n^2`` triangles."""
    axis = np.linspace(0.0, size, n + 1)
    x, y = np.meshgrid(axis, axis, indexing="xy")
    points = np.column_stack([x.ravel(), y.ravel(), np.zeros(x.size)])
    idx = np.arange((n + 1) ** 2).reshape(n + 1, n + 1)
    lower_left, lower_right = idx[:-1, :-1].ravel(), idx[:-1, 1:].ravel()
    upper_right, upper_left = idx[1:, 1:].ravel(), idx[1:, :-1].ravel()
    triangles = np.vstack([np.column_stack([lower_left, lower_right, upper_right]),
                           np.column_stack([lower_left, upper_right, upper_left])])
    return SurfaceMesh(points, triangles)


def icosphere(subdivisions: int = 3) -> SurfaceMesh:
    """The unit sphere, as a repeatedly subdivided icosahedron."""
    phi = (1.0 + np.sqrt(5.0)) / 2.0
    points = np.array([[-1, phi, 0], [1, phi, 0], [-1, -phi, 0], [1, -phi, 0],
                       [0, -1, phi], [0, 1, phi], [0, -1, -phi], [0, 1, -phi],
                       [phi, 0, -1], [phi, 0, 1], [-phi, 0, -1], [-phi, 0, 1]], dtype=float)
    triangles = np.array([[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11],
                          [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
                          [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9],
                          [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]],
                         dtype=np.int64)

    for _ in range(subdivisions):
        midpoint: dict[tuple[int, int], int] = {}
        vertices = list(points)
        faces = []

        def split(a: int, b: int) -> int:
            key = (min(a, b), max(a, b))
            if key not in midpoint:
                midpoint[key] = len(vertices)
                vertices.append(0.5 * (points[a] + points[b]))
            return midpoint[key]

        for a, b, c in triangles:
            ab, bc, ca = split(a, b), split(b, c), split(c, a)
            faces += [[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]]
        points = np.array(vertices)
        triangles = np.array(faces, dtype=np.int64)

    return SurfaceMesh(points / np.linalg.norm(points, axis=1)[:, None], triangles)


def write_vtu(path: Path, points: ArrayLike, triangles: ArrayLike,
              point_data: Mapping[str, ArrayLike]) -> Path:
    """Write a triangle mesh in the format the curved-surface runs use."""
    grid = vtk.vtkUnstructuredGrid()
    vtk_points = vtk.vtkPoints()
    vtk_points.SetData(numpy_to_vtk(np.ascontiguousarray(points, dtype=float), deep=True))
    grid.SetPoints(vtk_points)
    cells = vtk.vtkCellArray()
    for tri in np.asarray(triangles, dtype=np.int64):
        cells.InsertNextCell(3)
        for v in tri:
            cells.InsertCellPoint(int(v))
    grid.SetCells(vtk.VTK_TRIANGLE, cells)
    for name, values in point_data.items():
        array = numpy_to_vtk(np.ascontiguousarray(values, dtype=float), deep=True)
        array.SetName(name)
        grid.GetPointData().AddArray(array)
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(grid)
    writer.Write()
    return path


def write_vti(path: Path, nx: int, ny: int, point_data: Mapping[str, ArrayLike],
              origin: tuple[float, float] = (0.0, 0.0),
              spacing: tuple[float, float] = (1.0, 1.0)) -> Path:
    """Write structured 2D data in the format the flat runs use."""
    image = vtk.vtkImageData()
    image.SetDimensions(nx, ny, 1)
    image.SetOrigin(origin[0], origin[1], 0.0)
    image.SetSpacing(spacing[0], spacing[1], 1.0)
    for name, values in point_data.items():
        array = numpy_to_vtk(np.ascontiguousarray(values, dtype=float).ravel(), deep=True)
        array.SetName(name)
        image.GetPointData().AddArray(array)
    writer = vtk.vtkXMLImageDataWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(image)
    writer.Write()
    return path


def half_plane_mesh(nx: int = 145, ny: int = 91) -> tuple[SurfaceMesh, FloatArray]:
    """Upper-half-plane mesh and y coordinates for the metric n = 1/y."""
    x = np.linspace(-3.0, 3.0, nx)
    y = np.linspace(0.4, 4.0, ny)
    X, Y = np.meshgrid(x, y, indexing="xy")
    points = np.column_stack([X.ravel(), Y.ravel(), np.zeros(X.size)])
    idx = np.arange(nx * ny).reshape(ny, nx)
    lower_left, lower_right = idx[:-1, :-1].ravel(), idx[:-1, 1:].ravel()
    upper_right, upper_left = idx[1:, 1:].ravel(), idx[1:, :-1].ravel()
    triangles = np.vstack([np.column_stack([lower_left, lower_right, upper_right]),
                           np.column_stack([lower_left, upper_right, upper_left])])
    return SurfaceMesh(points, triangles), Y.ravel()


def hyperbolic_distance(a: FloatArray, b: FloatArray) -> FloatArray:
    """Closed-form distance in the upper half plane with the metric ``|dx| / y``."""
    a = np.atleast_2d(a)
    b = np.atleast_2d(b)
    chord = (b[:, 0] - a[:, 0]) ** 2 + (b[:, 1] - a[:, 1]) ** 2
    return np.arccosh(1.0 + chord / (2.0 * a[:, 1] * b[:, 1]))


@pytest.fixture
def grid() -> SurfaceMesh:
    return grid_mesh()


@pytest.fixture
def sphere() -> SurfaceMesh:
    return icosphere()
