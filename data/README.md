# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: CC-BY-4.0

ukb-atlas data
-----------------

Using https://github.com/ComputationalPhysiology/ukb-atlas

@misc{Finsberg2025,
  doi = {10.5281/ZENODO.14840907},
  url = {https://zenodo.org/doi/10.5281/zenodo.14840907},
  author = {Finsberg,  Henrik and Pankewitz,  Lisa R},
  title = {UK Biobank atlas - mesh generation},
  publisher = {Zenodo},
  year = {2025},
  copyright = {MIT License}
}

Cite as:
--------------

Finsberg, H., & Pankewitz, L. R. (2025). UK Biobank atlas - mesh generation (v0.2.0). Zenodo. https://doi.org/10.5281/zenodo.14840907

Atlas from https://www.cardiacatlas.org/biventricular-modes/

Mesh of the cardiac surface
-----------------------------

`data/heart.msh`, the mesh of the scenario `heart`, is not part of the repository. The script

```
./data/heart.sh
```

downloads the atlas, computes the surfaces of its mean shape at end-diastole with ukb-atlas 0.2.0,
and remeshes the epicardial surface with Gmsh 4.13.1 and `heart.geo`.
It needs Python with `venv` and network access, and takes a few minutes.
The mesh has about 140000 vertices and a mean edge length of 0.49.
It has the resolution of the mesh used for the published simulations, but not the same vertices.

ukb-atlas is available under the MIT License, Copyright (c) 2024 Computational Physiology at Simula
Research Laboratory. The atlas is described in Mauger et al. (2019), J. Cardiovasc. Magn. Reson. 21, 41,
https://doi.org/10.1186/s12968-019-0551-6

Origin of coronary arteries:
-------------------------------

The left and right ventricle originate at the base of the aorta.
Using ParaView, we roughly selected the positions coordinates as

```
-14.6428 21.1399 37.5829
-23.9962 9.63808 23.1206
```
