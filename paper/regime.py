# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""Runs of the regime diagram, their load factor and the loading time of the intact medium.

    python regime.py

prints Delta P_0/W_0 of the intact medium, Q_c and the loading time t_L of every capacitance.

The runs are those of ``convergence/regime_diagram.py`` under ``$REGIME_RUNS`` (default ``regime_runs``). The
load-factor series written by ``chi_series.py`` are under ``$REGIME_CHI``, by default ``$REGIME_RUNS/chi``.
"""

import os
import re
import sys
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

sys.path.append(str(Path(__file__).resolve().parents[1] / "convergence"))
import erosion_runs as er  # noqa: E402
import regime_diagram as rd  # noqa: E402
from eikonal import minkowski  # noqa: E402
from eikonal.mesh import SurfaceMesh  # noqa: E402
from eikonal.model import slowness  # noqa: E402
from eikonal.solver import fast_marching  # noqa: E402

RUNS = Path(os.environ.get("REGIME_RUNS", "regime_runs"))
CHI = Path(os.environ.get("REGIME_CHI", RUNS / "chi"))
SIGMA0 = float(er.permeability(rd.MEAN_SOLIDITY))
"""Conductivity of the intact medium."""
RAMP = rd.RAMP_UP_TIME
SI_WIDTH_IN = 505.69 / 72.0
"""Text width of the supporting information."""

DERR_SCALE = ((0.148, "#061d46"), (0.204, "#102b5a"), (0.261, "#1f3870"), (0.317, "#324884"), (0.374, "#425698"),
              (0.430, "#5867a8"), (0.486, "#6c79ba"), (0.543, "#808ac7"), (0.599, "#989cd6"), (0.656, "#b0ade0"),
              (0.712, "#c7c1e9"), (0.769, "#dfd2ed"), (0.825, "#f6e7f2"))
"""Solid fraction and its colour in Derr et al., Phys. Rev. Lett. 125, 158002 (2020), Fig. 3."""
FIELD_CMAP = LinearSegmentedColormap.from_list("derr", [(0.0, DERR_SCALE[0][1]), *DERR_SCALE, (1.0, DERR_SCALE[-1][1])])
"""Colour scale of the solid fraction on [0, 1], constant outside the range of DERR_SCALE."""


def rate_ratio(capacitance):
    """k_b / k_r = C k_b / Sigma_0 with k_b = 1."""
    return capacitance / SIGMA0


def outputs(run):
    """Checkpoint files and times of a run with a clean record and a checkpoint at its end time."""
    record = minkowski.record(run)
    entries = re.findall(r'timestep="([^"]+)"[^>]*file="([^"]+)"', (run / minkowski.COLLECTION).read_text())
    times = np.array([float(t) for t, _ in entries])
    end = float(str(record["parameters"]["TimeLoop.TEnd"]).rstrip("s"))
    if abs(times[-1] - end) > 1e-6 * end:
        raise RuntimeError(f"{run}: no checkpoint at the end time")
    return [run / f for _, f in entries], times


class Grid:
    """Vertex grid of a run, with the inflow segment on the bottom edge as source and the top edge as sink."""

    def __init__(self, vti):
        self.mesh = SurfaceMesh.from_vti(vti)
        xs, ys = np.unique(self.mesh.points[:, 0]), np.unique(self.mesh.points[:, 1])
        self.shape = (len(ys), len(xs))
        self.h = float(xs[1] - xs[0])
        self.source = np.flatnonzero(np.abs(xs) <= 0.5 * rd.INFLOW_LENGTH + 1e-9)
        dual = np.full(len(xs), self.h)
        dual[[0, -1]] *= 0.5
        self.sink_weights = dual / dual.sum()

    def strength(self, g):
        """W[g]: shortest weighted distance from the source in the metric sqrt(psi(g)), averaged over the sink."""
        distance = fast_marching(self.mesh, self.source, slowness(np.ravel(g))).reshape(self.shape)
        return float(distance[-1] @ self.sink_weights)

    def drop(self, p):
        """Delta P: mean potential on the source vertices minus its average over the sink."""
        return float(p[0, self.source].mean() - p[-1] @ self.sink_weights)


def darcy(permeability, spacing, source, flow_rate):
    """Steady potential by vertex-centred finite volumes on a square grid indexed [row along y, column along x].

    The flow rate enters through the bottom-edge vertices ``source`` and leaves uniformly through the top edge;
    the side edges are closed.
    """
    k = np.asarray(permeability, dtype=float)
    ny, nx = k.shape
    index = np.arange(ny * nx).reshape(ny, nx)
    rows, cols, vals = [], [], []
    # a face between two boundary vertices belongs to one cell only and is half as long
    along_x = np.ones((ny, nx - 1))
    along_x[[0, -1], :] = 0.5
    along_y = np.ones((ny - 1, nx))
    along_y[:, [0, -1]] = 0.5
    for a, b, c in ((index[:, :-1], index[:, 1:], 0.5 * (k[:, :-1] + k[:, 1:]) * along_x),
                    (index[:-1, :], index[1:, :], 0.5 * (k[:-1, :] + k[1:, :]) * along_y)):
        a, b, c = a.ravel(), b.ravel(), c.ravel()
        rows += [a, b, a, b]
        cols += [a, b, b, a]
        vals += [c, c, -c, -c]
    dual = np.full(nx, spacing)
    dual[[0, -1]] *= 0.5
    rhs = np.zeros((ny, nx))
    rhs[0, source] = flow_rate * dual[source] / dual[source].sum()
    rhs[-1] -= flow_rate * dual / dual.sum()
    matrix = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                        shape=(ny * nx, ny * nx)).tolil()
    b = rhs.ravel()
    matrix[0, :] = 0.0
    matrix[0, 0] = 1.0
    b[0] = 0.0
    return spsolve(matrix.tocsr(), b).reshape(ny, nx)


def intact_load():
    """Delta P_0/W_0 of the intact medium at the flow rate of the runs, from the steady Darcy solve."""
    files, _ = outputs(RUNS / rd.tile_run(0.0, 0.0))
    first = er.read_vti(files[0])
    grid = Grid(files[0])
    potential = darcy(er.permeability(first["phi"]), grid.h, grid.source, rd.FLOW_RATE)
    return grid.drop(potential) / grid.strength(first["g"])


def ramp_response(t, relaxation_rate):
    """Potential difference of the intact medium under the ramp, in units of its steady value at the flow rate Q."""
    if relaxation_rate is None:
        return min(1.0, t / RAMP)
    k = relaxation_rate
    if t <= RAMP:
        return t / RAMP - (1.0 - np.exp(-k * t)) / (k * RAMP)
    at_ramp = 1.0 - (1.0 - np.exp(-k * RAMP)) / (k * RAMP)
    return np.exp(-k * (t - RAMP)) * at_ramp + 1.0 - np.exp(-k * (t - RAMP))


def loading_time(capacitance, load):
    """t_L: time at which the potential difference of the intact medium reaches W_0, for Delta P_0/W_0 = load."""
    k = None if capacitance == 0 else SIGMA0 / capacitance
    return brentq(lambda t: load * ramp_response(t, k) - 1.0, 1e-9, 1e9)


def chi_file(run):
    """File of the load-factor series of a run given relative to $REGIME_RUNS."""
    return CHI / ("__".join(Path(run).parts) + ".npz")


def chi(run):
    """Times and load factor Delta P/W[g(t)] of a run."""
    data = np.load(chi_file(run))
    return data["time"], data["drop"] / data["strength"]


def joined(first, then):
    """Series ``first`` continued by the outputs of ``then`` after its end."""
    t, c = chi(first)
    t_then, c_then = chi(then)
    later = t_then > t[-1]
    return np.concatenate([t, t_then[later]]), np.concatenate([c, c_then[later]])


def load_factor(capacitance, rate):
    """Load factor over time as drawn in main text Fig. 2(B): densely written runs at early times, then the tile."""
    if capacitance == 0.0:
        main = Path("series") / rd.series_name(rate, rd.SERIES[rate][0])
        if rate in rd.FINE_START_RATES:
            return joined(Path("series") / rd.series_name(rate, rd.FINE_START[0]), main)
        return chi(main)
    return joined(Path("early") / f"C{capacitance:g}_kg{rate:g}", rd.tile_run(capacitance, rate))


def main():
    load = intact_load()
    print(f"Delta P_0/W_0 = {load:.4f}, Q_c = Q W_0/Delta P_0 = {rd.FLOW_RATE / load:.4f}")
    for capacitance in rd.CAPACITANCES:
        t_load = loading_time(capacitance, load)
        print(f"C = {capacitance:g}, k_b/k_r = {rate_ratio(capacitance):g}: t_L = {t_load:.4g}")


if __name__ == "__main__":
    main()
