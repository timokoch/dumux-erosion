Erosion model
===================

This repository contains a DuMux application for simulating erosion in porous media in 2D, 3D, and on embedded surfaces.
The model is based on the generalized model of dynamics in threshold materials described in
the manuscript "Self-organized adaptive branching in frangible matter"
by P.L.B. Fischer, J. Tauber, T. Koch, L. Mahadevan (2025). The erosion model
presented here extends an earlier model by Derr et al. (2020) Phys. Rev. Lett., [10.1103/PhysRevLett.125.158002](https://doi.org/10.1103/PhysRevLett.125.158002)
proposing a dynamic description of non-local effects,
an implementation on unstructured meshes and manifolds,
and a control-volume finite element discretization method in space.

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
Fischer, Tauber, Koch, Mahadevan (2025) (see above).


Acknowledgement
=========================

The code is based on the [DuMux simulation framework](https://dumux.org/), which
makes use of the [Distributed Unified Numerics Environment (DUNE)](https://www.dune-project.org/).
I/O is efficient and easy due to [GridFormat](https://github.com/dglaeser/gridformat).
Visualizations included in this repo have been made with [ParaView](https://www.paraview.org/).
DuMux-erosion in an application developed by Timo Koch.
