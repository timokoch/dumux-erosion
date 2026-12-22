# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from conftest import grid_mesh, icosphere, write_vti, write_vtu
from eikonal.mesh import SurfaceMesh


def test_rejects_arrays_of_the_wrong_shape() -> None:
    with pytest.raises(ValueError, match="points"):
        SurfaceMesh(np.zeros((4, 2)), np.zeros((1, 3), dtype=np.int64))
    with pytest.raises(ValueError, match="triangles"):
        SurfaceMesh(np.zeros((4, 3)), np.zeros((1, 4), dtype=np.int64))


def test_triangle_areas_add_up_to_the_square() -> None:
    mesh = grid_mesh(n=4, size=2.0)
    assert mesh.tri_area.sum() == pytest.approx(4.0)
    assert np.allclose(mesh.tri_area, mesh.tri_area[0])


def test_normals_are_unit_and_point_up_for_a_flat_grid(grid: SurfaceMesh) -> None:
    assert np.allclose(np.linalg.norm(grid.tri_normal, axis=1), 1.0)
    assert np.allclose(grid.tri_normal, [0.0, 0.0, 1.0])


def test_vertex_areas_partition_the_surface(sphere: SurfaceMesh) -> None:
    assert sphere.vertex_area.sum() == pytest.approx(sphere.tri_area.sum())
    assert (sphere.vertex_area > 0).all()


def test_edges_are_unique_and_sorted() -> None:
    mesh = grid_mesh(n=1)
    assert len(mesh.edges) == 5
    assert (mesh.edges[:, 0] < mesh.edges[:, 1]).all()


def test_neighbours_agree_with_the_edge_list(grid: SurfaceMesh) -> None:
    for a, b in grid.edges:
        assert b in grid.neighbours[a]
        assert a in grid.neighbours[b]
    assert sum(len(n) for n in grid.neighbours) == 2 * len(grid.edges)


def test_triangles_at_a_vertex_really_contain_it(sphere: SurfaceMesh) -> None:
    for vertex in (0, 17, len(sphere.points) - 1):
        incident = sphere.triangles_at(vertex)
        assert len(incident) > 0
        assert (sphere.triangles[incident] == vertex).any(axis=1).all()


def test_boundary_is_the_rim_of_an_open_surface_and_empty_on_a_closed_one(
        grid: SurfaceMesh, sphere: SurfaceMesh) -> None:
    x, y = grid.points[:, 0], grid.points[:, 1]
    on_rim = (x == x.min()) | (x == x.max()) | (y == y.min()) | (y == y.max())
    assert np.array_equal(grid.boundary_vertices, on_rim)
    assert not sphere.boundary_vertices.any()


def test_vtu_round_trip(tmp_path: Path) -> None:
    mesh = icosphere(subdivisions=1)
    phi = np.linspace(0.0, 1.0, len(mesh.points))
    path = write_vtu(tmp_path / "shape-00003.vtu", mesh.points, mesh.triangles, {"phi": phi})

    read = SurfaceMesh.from_vtu(path)
    assert np.allclose(read.points, mesh.points)
    assert np.array_equal(read.triangles, mesh.triangles)
    assert np.allclose(read.point_data["phi"], phi)


def test_vtu_reader_rejects_cells_that_are_not_triangles(tmp_path: Path) -> None:
    import vtk

    grid = vtk.vtkUnstructuredGrid()
    points = vtk.vtkPoints()
    for p in [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]:
        points.InsertNextPoint(*p)
    grid.SetPoints(points)
    quad = vtk.vtkCellArray()
    quad.InsertNextCell(4)
    for v in range(4):
        quad.InsertCellPoint(v)
    grid.SetCells(vtk.VTK_QUAD, quad)
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(tmp_path / "quads.vtu"))
    writer.SetInputData(grid)
    writer.Write()

    with pytest.raises(ValueError, match="pure triangle mesh"):
        SurfaceMesh.from_vtu(tmp_path / "quads.vtu")


def test_vti_becomes_a_flat_triangulated_sheet(tmp_path: Path) -> None:
    nx, ny = 4, 3
    values = np.arange(nx * ny, dtype=float)
    path = write_vti(tmp_path / "flat-00000.vti", nx, ny, {"phi": values},
                     origin=(-1.0, -2.0), spacing=(0.5, 0.25))

    mesh = SurfaceMesh.from_vti(path)
    assert len(mesh.points) == nx * ny
    assert len(mesh.triangles) == 2 * (nx - 1) * (ny - 1)
    assert np.allclose(mesh.points[0], [-1.0, -2.0, 0.0])
    assert np.allclose(mesh.points[1], [-0.5, -2.0, 0.0])
    assert np.allclose(mesh.points[nx], [-1.0, -1.75, 0.0])
    assert np.allclose(mesh.point_data["phi"], values)
    assert mesh.tri_area.sum() == pytest.approx((nx - 1) * 0.5 * (ny - 1) * 0.25)
