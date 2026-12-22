#!/usr/bin/env bash
set -e

git clone -b v2.11.0 https://gitlab.dune-project.org/core/dune-common.git
git clone -b v2.11.0 https://gitlab.dune-project.org/core/dune-geometry.git
git clone -b v2.11.0 https://gitlab.dune-project.org/core/dune-grid.git
git clone -b v2.11.0 https://gitlab.dune-project.org/core/dune-istl.git
git clone -b v2.11.0 https://gitlab.dune-project.org/core/dune-localfunctions.git
git clone -b v2.11.0 https://gitlab.dune-project.org/extensions/dune-alugrid.git
git clone https://git.iws.uni-stuttgart.de/dumux-repositories/dumux.git
git -C dumux checkout 2b2ec4261e4564dbbe61bb707ef645c9cc4e9a54
git -C dumux submodule update --init deps/gridformat

# configure & build libs
./dune-common/bin/dunecontrol --opts=dumux-erosion/cmake.opts cmake
./dune-common/bin/dunecontrol --opts=dumux-erosion/cmake.opts make -j
