# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Predict source-to-sink corridors or distributed-sink drainage from route costs."""

from __future__ import annotations

import numpy as np

from .arrays import ArrayLike, FloatArray
from .mesh import SurfaceMesh


def excess_cost(cost_from_source: ArrayLike, cost_from_sink: ArrayLike) -> FloatArray:
    """T_source + T_sink minus its minimum: zero on the cheapest route.

    Low values identify the predicted source-to-sink corridor.
    """
    total = (np.asarray(cost_from_source, dtype=float)
             + np.asarray(cost_from_sink, dtype=float))
    return np.asarray(total - total.min())


def flow_accumulation(mesh: SurfaceMesh, cost: ArrayLike) -> FloatArray:
    """Area draining through each vertex down the cost.

    Split drainage among downhill neighbours in proportion to slope to reduce
    mesh-aligned striping.
    """
    cost = np.asarray(cost, dtype=float)
    accumulated = np.array(mesh.vertex_area, dtype=float)

    # Descending cost ensures incoming drainage is complete before it is passed on.
    order = np.argsort(cost)[::-1]
    points, neighbours = mesh.points, mesh.neighbours

    for v in order:
        c_v = cost[v]
        downhill, slopes = [], []
        for w in neighbours[v]:
            if cost[w] < c_v:
                downhill.append(w)
                slopes.append((c_v - cost[w]) / float(np.linalg.norm(points[v] - points[w])))
        if not downhill:
            continue
        share = np.asarray(slopes) / np.sum(slopes)
        for w, s in zip(downhill, share):
            accumulated[w] += accumulated[v] * s
    return accumulated
