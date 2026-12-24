#!/usr/bin/env bash
# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

# Downloads the biventricular atlas and writes data/heart.msh.

set -euo pipefail

data=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

python3 -m venv "$work/env"
"$work/env/bin/pip" install --quiet ukb-atlas==0.2.0 gmsh==4.13.1

cp "$data/heart.geo" "$work"
cd "$work"
UKB_CACHE_DIR="$work" env/bin/ukb-atlas data --case ED
env/bin/python env/bin/gmsh -2 -format msh2 heart.geo -o heart.msh
mv heart.msh "$data/heart.msh"
echo "Wrote $data/heart.msh"
