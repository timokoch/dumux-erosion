# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Area-weighted ranking scores for predicted channels, with tied scores grouped."""

from __future__ import annotations

import numpy as np

from .arrays import ArrayLike, BoolArray, FloatArray


def _as_scored(score: ArrayLike, positive: ArrayLike,
               weights: ArrayLike | None) -> tuple[FloatArray, BoolArray, FloatArray]:
    s = np.asarray(score, dtype=float)
    p = np.asarray(positive, dtype=bool)
    w = np.ones(len(s)) if weights is None else np.asarray(weights, dtype=float)
    return s, p, w


def prevalence(positive: ArrayLike, weights: ArrayLike | None = None) -> float:
    """Weighted fraction of the surface that is positive -- the chance level."""
    p = np.asarray(positive, dtype=bool)
    w = np.ones(len(p)) if weights is None else np.asarray(weights, dtype=float)
    return float(np.average(p, weights=w))


def average_precision(score: ArrayLike, positive: ArrayLike,
                      weights: ArrayLike | None = None) -> float:
    """Area under the weighted precision-recall curve; tied scores share a threshold."""
    s, p, w = _as_scored(score, positive, weights)
    order = np.argsort(-s, kind="stable")
    hit = np.cumsum(w[order] * p[order])
    selected = np.cumsum(w[order])
    total = hit[-1]
    if total <= 0:
        return float("nan")
    # A threshold cannot split equal scores.
    ranked = s[order]
    cut = np.concatenate([ranked[:-1] != ranked[1:], [True]])
    precision = hit[cut] / np.maximum(selected[cut], 1e-300)
    recall = hit[cut] / total
    return float(np.sum(np.diff(np.concatenate([[0.0], recall])) * precision))


def enrichment(score: ArrayLike, positive: ArrayLike,
               weights: ArrayLike | None = None) -> float:
    """Average precision divided by the positive area fraction (chance level)."""
    return average_precision(score, positive, weights) / prevalence(positive, weights)
