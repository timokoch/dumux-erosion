# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

import numpy as np
import pytest

from eikonal.skill import average_precision, enrichment, prevalence

SCORE = np.array([0.9, 0.8, 0.7, 0.6, 0.5, 0.4])
POSITIVE = np.array([True, True, False, False, False, False])


def test_prevalence_is_the_weighted_positive_fraction() -> None:
    assert prevalence(POSITIVE) == pytest.approx(1 / 3)
    weights = np.array([5.0, 5.0, 1.0, 1.0, 1.0, 1.0])
    assert prevalence(POSITIVE, weights) == pytest.approx(10 / 14)


def test_a_perfect_ranking_scores_one() -> None:
    assert average_precision(SCORE, POSITIVE) == pytest.approx(1.0)


def test_an_uninformative_ranking_scores_chance() -> None:
    flat = np.zeros(len(POSITIVE))
    assert average_precision(flat, POSITIVE) == pytest.approx(prevalence(POSITIVE))
    assert enrichment(flat, POSITIVE) == pytest.approx(1.0)


def test_weighting_a_sample_is_the_same_as_repeating_it() -> None:
    score = np.array([0.9, 0.5, 0.2])
    positive = np.array([True, False, False])
    weights = np.array([2.0, 1.0, 1.0])
    repeated_score = np.array([0.9, 0.9, 0.5, 0.2])
    repeated_positive = np.array([True, True, False, False])
    assert average_precision(score, positive, weights) == pytest.approx(
        average_precision(repeated_score, repeated_positive))


def test_a_partly_right_ranking_lands_between_chance_and_perfect() -> None:
    muddled = np.array([0.9, 0.6, 0.8, 0.7, 0.5, 0.4])
    assert prevalence(POSITIVE) < average_precision(muddled, POSITIVE) < 1.0


def test_enrichment_reports_average_precision_in_units_of_chance() -> None:
    assert enrichment(SCORE, POSITIVE) == pytest.approx(
        average_precision(SCORE, POSITIVE) / prevalence(POSITIVE))


def test_average_precision_is_undefined_without_positives() -> None:
    assert np.isnan(average_precision(SCORE[:4], np.zeros(4, dtype=bool)))


def test_average_precision_does_not_depend_on_how_ties_are_ordered() -> None:
    tied = np.array([1.0, 1.0, 1.0, 0.0])
    first = np.array([True, False, False, False])
    last = np.array([False, False, True, False])
    assert average_precision(tied, first) == pytest.approx(average_precision(tied, last))
