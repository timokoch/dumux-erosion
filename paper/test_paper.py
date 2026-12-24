# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""Exact cases of the Darcy solve, the loading time and the network capacitance, the Bessel kernel, and the runs of
the row of the largest capacitance."""

import numpy as np
import pytest
from scipy import integrate, special
from scipy.integrate import solve_ivp

import dielectric
import fig_bottom_row
import regime as rg


def test_darcy_uniform_strip():
    """Inflow along the whole bottom edge of a uniform medium: linear potential, drop Q H / (K W)."""
    ny, nx, h, k, flow = 9, 7, 0.5, 2.0, 0.3
    potential = rg.darcy(np.full((ny, nx), k), h, np.arange(nx), flow)
    drop = flow * (ny - 1) * h / (k * (nx - 1) * h)
    assert np.allclose(potential[0] - potential[-1], drop, rtol=1e-12)
    assert np.allclose(np.diff(potential, axis=0), -drop / (ny - 1), rtol=1e-12)


@pytest.mark.parametrize("capacitance", [0.1, 10.0, 1000.0])
def test_loading_time_solves_the_charging_equation(capacitance):
    """C dDeltaP/dt + Sigma_0 DeltaP = Sigma_0 DeltaP_0 q_in/Q, DeltaP(0) = 0, reaches W_0 at t_L."""
    load = 10.0
    t_load = rg.loading_time(capacitance, load)
    k = rg.SIGMA0 / capacitance
    solution = solve_ivp(lambda t, p: k * (load * min(1.0, t / rg.RAMP) - p), (0.0, t_load), [0.0],
                         rtol=1e-11, atol=1e-13, max_step=rg.RAMP / 50)
    assert solution.y[0, -1] == pytest.approx(1.0, rel=1e-7)


def test_loading_time_without_capacitance():
    assert rg.loading_time(0.0, 10.0) == pytest.approx(rg.RAMP / 10.0, rel=1e-12)


def test_network_capacitance_against_pseudoinverse():
    n, bonds, source, sink = dielectric.lattice(half=4)
    laplacian = np.zeros((n, n))
    for a, b in bonds:
        laplacian[[a, b], [a, b]] += 1.0
        laplacian[a, b] -= 1.0
        laplacian[b, a] -= 1.0
    charge = np.zeros(n)
    charge[source] = 1.0
    charge[sink] = -1.0 / len(sink)
    potential = np.linalg.pinv(laplacian) @ charge
    resistance = potential[source].mean() - potential[sink].mean()
    assert dielectric.network_capacitance(n, bonds, source, sink) == pytest.approx(1.0 / resistance, rel=1e-10)


@pytest.mark.parametrize("r", [0.05, 0.3, 1.5])
def test_bessel_kernel_averages_gaussians(r):
    """K_xi = K_0(r/xi)/(2 pi xi^2) is the Gaussian of standard deviation sqrt(2 D s) averaged with k_g e^{-k_g s}."""
    diffusivity, rate = 1.3, 4.0
    xi = np.sqrt(diffusivity / rate)

    def gaussian(sigma):
        return np.exp(-r**2 / (2 * sigma**2)) / (2 * np.pi * sigma**2)

    average = integrate.quad(lambda s: rate * np.exp(-rate * s) * gaussian(np.sqrt(2 * diffusivity * s)),
                             0, np.inf, limit=200)[0]
    assert average == pytest.approx(special.k0(r / xi) / (2 * np.pi * xi**2), rel=1e-8)


@pytest.mark.parametrize("wavenumber", [0.1, 0.5])
def test_kernel_symbols(wavenumber):
    """Fourier symbols 1/(1 + xi^2 k^2) of K_xi and exp(-xi^2 k^2) of G_{sqrt(2) xi}, which agree to second order."""
    xi = 0.7
    symbol_k = integrate.quad(lambda r: special.k0(r / xi) / xi**2 * special.j0(wavenumber * r) * r, 0, np.inf,
                              limit=400)[0]
    symbol_g = integrate.quad(lambda r: np.exp(-r**2 / (4 * xi**2)) / (2 * xi**2) * special.j0(wavenumber * r) * r,
                              0, np.inf, limit=400)[0]
    assert symbol_k == pytest.approx(1.0 / (1.0 + (xi * wavenumber) ** 2), rel=1e-7)
    assert symbol_g == pytest.approx(np.exp(-(xi * wavenumber) ** 2), rel=1e-7)


def test_the_runs_of_the_bottom_row_end_together():
    params = dict(rg.rd.runs())
    ends = [float(params[str(fig_bottom_row.run_dir(rate).relative_to(rg.RUNS))]["TimeLoop.TEnd"].rstrip("s"))
            for rate in fig_bottom_row.RATES]
    assert len(ends) == 13 and max(ends) / min(ends) < 1.002
