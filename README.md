Self-organized adaptive branching in frangible matter
===================

This repository contains a DuMux application for simulating frangible (threshold) materials in 2D, 3D, and on embedded surfaces.
Such materials switch from resisting to permitting flow once local stresses exceed a threshold;
examples are soft porous media eroded by flow and insulators under electrical breakdown.
The model is described in the manuscript "Self-organized adaptive branching in frangible matter"
by P.L.B. Fischer, J. Tauber, T. Koch, L. Mahadevan (2026).
It extends an earlier erosion model by Derr et al. (2020) Phys. Rev. Lett., [10.1103/PhysRevLett.125.158002](https://doi.org/10.1103/PhysRevLett.125.158002)
with a dynamic description of non-local effects,
an implementation on unstructured meshes and manifolds,
and a control-volume finite element discretization method in space.

<img src="./doc/img/regime_diagram.png" alt="regime diagram" width="500">

The relative rates of degradation $k_b$, threshold evolution $k_g$ and flow response $k_r$ span a regime diagram
whose limiting cases are erosion, an eikonal state, fingering and dielectric breakdown.
The image shows the solid fraction $\phi$ at the end of runs that start from the same random medium,
with flow entering at the bottom centre and leaving through the top.
In the equations below $k_b = 1$, and $k_r = \Sigma_0/C$ with the conductivity $\Sigma_0 = \Sigma(0.8)$ of the intact medium.

![erosion demo](./doc/img/erosion_demo.png)

![erosion demo2](./doc/img/erosion_demo2.png)

![erosion demo2](./doc/img/erosion_demo3.png)

The implemented governing equations are

```math
\begin{align}
\kappa \frac{\partial u}{\partial t} - \nabla \cdot \left( \Sigma(\phi) \nabla u + C \nabla \frac{\partial u}{\partial t} \right) &= 0, \\
\frac{\partial \phi}{\partial t} - \nabla \cdot \left( B \nabla \phi \right) &= -\phi \mathrm{max}\left\lbrace 0, ||\nabla u||^2 - \psi(g) \right\rbrace, \\
\frac{\partial g}{\partial t} - \nabla \cdot \left( D \nabla g \right) &= k_g (\phi - g),
\end{align}
```

where $u$ is the pressure, $\phi$ the solid volume fraction and $g$ the non-local field that sets the erosion threshold.
The conductivity is $\Sigma(\phi) = \frac{(1-\phi)^3}{\phi^2}$ and the threshold is
$\psi(g) = \frac{H(g)-H(0)}{H(1)-H(0)}$ with $H(g) = \frac{1}{2}\left[1 + \mathrm{tanh}(\omega (g - g^*))\right]$.
We erode where $||\nabla u||^2 > \psi(g)$.
$C$ is the flux capacitance. The small pseudo-compressibility $\kappa$ fixes the pressure level under pure Neumann boundary conditions.
The parameters are set in the input file:

| Symbol | Parameter |
| --- | --- |
| $\kappa$ | `ModelParameters.FluidCompressibility` |
| $C$ | `ModelParameters.FluxCapacitance` (default 0) |
| $B$ | `ModelParameters.SolidDiffusivity` (default 0) |
| $D$ | `ModelParameters.FieldDiffusivity` |
| $k_g$ | `ModelParameters.FieldRelaxationRate` |
| $\omega$ | `ModelParameters.Omega` |
| $g^*$ | `ModelParameters.PhiStar` |

Installation
=========================

Requirements
--------------

* cmake >= 3.22
* C++20 compliant compiler (e.g g++ >= 13 or clang >= 16)
* pkg-config
* SuiteSparse
* MUMPS 5 (optional)
* Python >= 3.11 with `click` for the driver script; the analysis and figure scripts also need the packages
  listed in `analysis/pyproject.toml`

Setup
--------------

Make a new folder (e.g. `dumux`) that will contain all modules.
Inside of this folder, clone this repo.
Folder structure would look like this

```
dumux
└───dumux-erosion
```

Then run from the top folder (`dumux`):

```
./dumux-erosion/setup.sh
```

to download the dependencies, DUNE 2.11.0 and DuMux at commit `2b2ec4261e`,
and to configure and build the project.
If you clone the dependencies by hand, check out these versions.
With `MUMPS_FLAGS` set in `dumux-erosion/cmake.opts`, the build also has `run_erosion_2d_mumps`,
the 2D executable with the direct solver MUMPS instead of ILU-preconditioned BiCGSTAB.

After that folder structure will look like this:

```
dumux
├───dumux-erosion
│    ├───build-cmake/app
│    ├───app
│    ├───CMakeLists.txt
│    ....
├───dune-common
├───dune-geometry
├───dune-grid
├───dune-istl
├───dune-localfunctions
├───dune-alugrid
└───dumux
```

Applications
=========================

Programs are build and run inside the build folder `build-cmake/app`. The build folder
mimicks the structure of the source folder `app` where you find the header files (source files).

Driver script
------------------------------------

In `dumux-erosion/build-cmake/app` you find the Python driver script `run_scenario.py`.

Run
```
python run_scenario.py --help
```

to see available options and the list of predefined scenarios to select from
each reproducing a result from the paper by
Fischer, Tauber, Koch, Mahadevan (2026) (see above).

The scenarios `3d_obstacle_ball` and `3d_obstacle_flatbox` place an obstacle in the network at the end of
scenario `3d_flow_q0.6`. Run that scenario first, in the same folder and with the same number of processes.
The obstacle has the permeability `BoundaryConditions.ObstaclePermeability`. Without this parameter its permeability
follows from the solid fraction, as everywhere else.

Regime diagram and figures of the paper
------------------------------------

`convergence/regime_diagram.py` runs the simulations of the regime diagram.
The scripts in `paper` draw the figures and compute the numbers of the paper from these runs (see `paper/README.md`);
`python paper/fig_regime_map.py OUT --readme` draws the regime diagram at the top of this file.

Data
=========================

The simulation results of the paper are published on Zenodo, [10.5281/zenodo.17214994](https://doi.org/10.5281/zenodo.17214994).

Citation
=========================

The releases of this repository are archived on Zenodo; [10.5281/zenodo.17219434](https://doi.org/10.5281/zenodo.17219434)
always leads to the latest one. Please cite the version you used, together with the manuscript named above.

Acknowledgement
=========================

The code is based on the [DuMux simulation framework](https://dumux.org/), which
makes use of the [Distributed Unified Numerics Environment (DUNE)](https://www.dune-project.org/).
I/O is efficient and easy due to [GridFormat](https://github.com/dglaeser/gridformat).
Visualizations included in this repo have been made with [ParaView](https://www.paraview.org/).
DuMux-erosion in an application developed by Timo Koch.
