# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Cache figure inputs as NumPy archives; refresh explicitly when inputs change."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Callable

import numpy as np

from .arrays import FloatArray

CACHE_ENV = "EIKONAL_CACHE"


def cache_dir() -> Path:
    return Path(os.environ.get(CACHE_ENV, Path.home() / ".cache" / "eikonal"))


def cached_arrays(name: str, compute: Callable[[], dict[str, FloatArray]],
                  refresh: bool = False) -> dict[str, FloatArray]:
    """Return ``compute()``, reading from and writing to the cache entry ``name``."""
    path = cache_dir() / f"{name}.npz"
    if path.exists() and not refresh:
        with np.load(path) as archive:
            return {k: archive[k] for k in archive.files}
    result = compute()
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **result) # type: ignore[arg-type]
    return result
