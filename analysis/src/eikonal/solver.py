# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Solve |grad T| = n on a triangulated surface by fast marching.

Triangle updates account for paths through face interiors.
"""

from __future__ import annotations

import heapq

import numpy as np

from .arrays import ArrayLike, FloatArray
from .mesh import SurfaceMesh


def _triangle_update(cost_a: float, cost_b: float, b: float, a: float,
                     cos_theta: float, sin_theta: float, slow: float) -> float | None:
    """Kimmel-Sethian update; return None when no causal interior path exists.

    Edges b and a join the updated vertex to cost_a and cost_b; theta is
    between them. Assume linear cost within the triangle.
    """
    if cost_a > cost_b:
        cost_a, cost_b = cost_b, cost_a
        a, b = b, a
    gap = cost_b - cost_a
    qa = a * a + b * b - 2.0 * a * b * cos_theta
    qb = 2.0 * b * gap * (a * cos_theta - b)
    qc = b * b * (gap * gap - slow * slow * a * a * sin_theta * sin_theta)
    disc = qb * qb - 4.0 * qa * qc
    if disc < 0.0 or qa <= 0.0:
        return None
    extra = (-qb + np.sqrt(disc)) / (2.0 * qa)
    if not gap < extra:
        return None
    lo = b * (extra - gap) / extra
    if not (a * cos_theta < lo < a / cos_theta if cos_theta > 0 else a * cos_theta < lo):
        return None
    return float(cost_a + extra)


def fast_marching(mesh: SurfaceMesh, source_vertices: ArrayLike,
                  slowness: ArrayLike) -> FloatArray:
    """Minimum route cost per vertex from sources at zero; unreachable vertices retain inf.

    Slowness is scalar or per vertex. Unit slowness gives geodesic distance.
    """
    n_pts = len(mesh.points)
    slow_at = np.broadcast_to(np.asarray(slowness, dtype=float), (n_pts,))
    cost = np.full(n_pts, np.inf)
    known = np.zeros(n_pts, dtype=bool)

    src = np.atleast_1d(np.asarray(source_vertices, dtype=np.int64))
    cost[src] = 0.0

    heap = [(float(cost[v]), int(v)) for v in src]
    heapq.heapify(heap)

    points, triangles = mesh.points, mesh.triangles

    while heap:
        c_v, v = heapq.heappop(heap)
        if known[v] or c_v > cost[v]:
            continue
        known[v] = True

        for tri in mesh.triangles_at(v):
            corners = triangles[tri]
            for c in corners:
                if known[c]:
                    continue
                o1, o2 = (int(x) for x in corners if x != c)
                e1 = points[o1] - points[c]
                e2 = points[o2] - points[c]
                b = float(np.linalg.norm(e1))
                a = float(np.linalg.norm(e2))
                cos_theta = min(1.0, max(-1.0, float(e1 @ e2) / (a * b)))
                sin_theta = np.sqrt(max(0.0, 1.0 - cos_theta * cos_theta))
                slow = float(slow_at[c])

                candidate = np.inf
                if known[o1] and known[o2]:
                    across = _triangle_update(cost[o1], cost[o2], b, a,
                                              cos_theta, sin_theta, slow)
                    if across is not None:
                        candidate = across
                if known[o1]:
                    candidate = min(candidate, cost[o1] + b * slow)
                if known[o2]:
                    candidate = min(candidate, cost[o2] + a * slow)

                if candidate < cost[c]:
                    cost[c] = candidate
                    heapq.heappush(heap, (float(candidate), int(c)))

    return cost
