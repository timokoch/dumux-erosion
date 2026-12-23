# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""Loading time and response time of the dielectric breakdown runs of main text Fig. 3 (SI Sec. S2).

    python dielectric.py

Lattice, thresholds and injection as in mahadevan-harvard/threshold-branching-dielectric at 8758e9a
(``initialize.squaredomain``, ``scripts/runsim_dielectric_linearsweep*.py``): 201 x 201 nodes, unit capacitance on
every bond, point source at the bottom centre, uniform flux sink along the top row. Before the first breakdown the
intact lattice only charges, Delta P = C_net^{-1} int_0^t q_in dt', so the strength W_0 is reached once the injected
charge is C_net W_0.
"""

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import spsolve

HALF = 100
EPS, DELTA, SEED = 1e-8, 0.7, 0
"""Conductivity of the intact bonds, width of the threshold distribution and seed of the runs."""
RUNS = [("A", 0.01, 1.0), ("A", 0.1, 1.0), ("A", 1.0, 1.0), ("B", 0.2, 100.0), ("B", 0.2, 1000.0),
        ("B", 0.2, 10000.0), ("C", 0.5, 1.0)]
"""Panel, flow rate Q and ramp time T of the runs."""


def lattice(half=HALF):
    """Node k * N + j at (j, k); bonds to the right first, then to the top; source and sink nodes."""
    n_side = 2 * half + 1
    index = np.arange(n_side * n_side).reshape(n_side, n_side)
    bonds = np.vstack([np.column_stack([index[:, :-1].ravel(), index[:, 1:].ravel()]),
                       np.column_stack([index[:-1, :].ravel(), index[1:, :].ravel()])])
    return n_side * n_side, bonds, np.array([half]), index[-1]


def network_capacitance(n, bonds, source, sink):
    """Charge per potential difference of the lattice with unit bond capacitance, flux sink."""
    m = len(bonds)
    incidence = sparse.coo_matrix((np.tile([-1.0, 1.0], m), (bonds.ravel(), np.repeat(np.arange(m), 2))),
                                  shape=(n, m)).tocsc()
    laplacian = (incidence @ incidence.T).tocsr()
    charge = np.zeros(n)
    charge[source] = 1.0 / len(source)
    charge[sink] = -1.0 / len(sink)
    # the potential is fixed at one node outside source and sink
    keep = np.setdiff1d(np.arange(n), [n // 2])
    potential = np.zeros(n)
    potential[keep] = spsolve(laplacian[keep][:, keep].tocsc(), charge[keep])
    return 1.0 / float(potential[source].mean() - potential[sink].mean())


def strength(n, bonds, source, sink):
    """W_0: mean over the sink of the smallest sum of thresholds along a path from the source."""
    thresholds = np.random.RandomState(SEED).uniform(low=0.5 - DELTA / 2, high=0.5 + DELTA / 2, size=len(bonds))
    graph = sparse.coo_matrix((thresholds, (bonds[:, 0], bonds[:, 1])), shape=(n, n)).tocsr()
    return float(dijkstra(graph, directed=False, indices=int(source[0]))[sink].mean())


def time_for_charge(charge, flow_rate, ramp):
    """t with int_0^t Q min(t'/T, 1) dt' = charge, and whether it falls in the ramp."""
    if charge <= flow_rate * ramp / 2:
        return np.sqrt(2 * ramp * charge / flow_rate), True
    return charge / flow_rate + ramp / 2, False


def main():
    n, bonds, source, sink = lattice()
    w0, c_net = strength(n, bonds, source, sink), network_capacitance(n, bonds, source, sink)
    length = 2 * HALF
    t_response = 2.0 / np.pi * length
    print(f"W_0 = {w0:.3f}, C_net = {c_net:.4f}, C_net W_0 = {c_net * w0:.3f}")
    print(f"t_M = (2/pi) (C/r) L/l_0 = {t_response:.1f} for L = {length}")
    for panel, flow_rate, ramp in RUNS:
        t_load, in_ramp = time_for_charge(c_net * w0, flow_rate, ramp)
        print(f"{panel} Q = {flow_rate:g}, T = {ramp:g}: t_L = {t_load:.4g} ({'during' if in_ramp else 'after'} the "
              f"ramp), eps t_L/C = {EPS * t_load:.1e}, t_L/t_M = {t_load / t_response:.2f}")


if __name__ == "__main__":
    main()
