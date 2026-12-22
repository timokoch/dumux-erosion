# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

import numpy as np
import pytest

from eikonal.model import G_STAR, OMEGA, psi, slowness, uniform_slowness


def test_psi_is_normalised_to_the_unit_interval() -> None:
    assert float(psi(0.0)) == pytest.approx(0.0)
    assert float(psi(1.0)) == pytest.approx(1.0)


def test_psi_rises_with_solidity() -> None:
    g = np.linspace(0.0, 1.0, 50)
    assert (np.diff(psi(g)) > 0).all()


def test_psi_matches_the_rescaled_tanh_step() -> None:
    g = 0.6
    def step(x: float) -> float:
        return float(0.5 * (1.0 + np.tanh(OMEGA * (x - G_STAR))))

    expected = (step(g) - step(0.0)) / (step(1.0) - step(0.0))
    assert float(psi(g)) == pytest.approx(expected)


def test_a_sharper_step_is_steeper_at_the_threshold() -> None:
    around = np.array([G_STAR - 0.01, G_STAR + 0.01])
    gentle = np.diff(psi(around, omega=4.0))
    sharp = np.diff(psi(around, omega=32.0))
    assert sharp > gentle


def test_slowness_is_the_square_root_of_psi_and_never_zero() -> None:
    g = np.linspace(0.0, 1.0, 20)
    assert np.allclose(slowness(g), np.sqrt(psi(g)), atol=1e-6)
    assert (slowness(g) > 0).all()
    assert float(slowness(-5.0)) > 0.0 # far below the step, psi underflows


def test_uniform_slowness_is_all_ones() -> None:
    assert np.array_equal(uniform_slowness(7), np.ones(7))
