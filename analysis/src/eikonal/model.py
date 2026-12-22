# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Threshold law psi(g) and eikonal slowness n = sqrt(psi(g)).

The blurred solidity g sets the erosion threshold |grad p|^2 > psi(g).
The integral of n ds is a weighted path length; its minimisers predict routes.
"""

from __future__ import annotations

import numpy as np

from .arrays import ArrayLike, FloatArray

OMEGA = 8.0

G_STAR = 0.8

MIN_PSI = 1e-12


def psi(g: ArrayLike, omega: float = OMEGA, g_star: float = G_STAR) -> FloatArray:
    """Tanh threshold centred on g_star, normalised to psi(0) = 0 and psi(1) = 1."""
    def step(x: ArrayLike) -> FloatArray:
        return np.asarray(0.5 * (1.0 + np.tanh(omega * (np.asarray(x, dtype=float) - g_star))))

    return (step(g) - step(0.0)) / (step(1.0) - step(0.0))


def slowness(g: ArrayLike, omega: float = OMEGA, g_star: float = G_STAR) -> FloatArray:
    """sqrt(psi(g)), floored because fast marching requires positive cost."""
    return np.sqrt(np.clip(psi(g, omega, g_star), MIN_PSI, None))


def uniform_slowness(n_vertices: int) -> FloatArray:
    """Unit slowness for the geometry-only reference metric."""
    return np.ones(n_vertices, dtype=float)
