# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from eikonal.arrays import FloatArray
from eikonal.cache import cache_dir, cached_arrays


@pytest.fixture(autouse=True)
def _cache_in_tmp_path(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("EIKONAL_CACHE", str(tmp_path / "cache"))


def test_the_cache_directory_follows_the_environment(tmp_path: Path) -> None:
    assert cache_dir() == tmp_path / "cache"


def test_the_second_call_reads_the_file_instead_of_computing() -> None:
    calls = []

    def compute() -> dict[str, FloatArray]:
        calls.append(1)
        return {"a": np.arange(3, dtype=float)}

    first = cached_arrays("thing", compute)
    second = cached_arrays("thing", compute)
    assert len(calls) == 1
    assert np.array_equal(first["a"], second["a"])
    assert (cache_dir() / "thing.npz").exists()


def test_refresh_recomputes_and_overwrites() -> None:
    values = iter([1.0, 2.0])

    def compute() -> dict[str, FloatArray]:
        return {"a": np.array([next(values)])}

    assert cached_arrays("thing", compute)["a"][0] == 1.0
    assert cached_arrays("thing", compute, refresh=True)["a"][0] == 2.0
    assert cached_arrays("thing", compute)["a"][0] == 2.0


def test_arrays_of_any_shape_survive_the_round_trip() -> None:
    original = {"table": np.arange(12, dtype=float).reshape(4, 3),
                "image": np.zeros((2, 2, 4))}
    cached_arrays("mixed", lambda: original)
    restored = cached_arrays("mixed", lambda: {})
    assert set(restored) == set(original)
    for key, value in original.items():
        assert np.array_equal(restored[key], value)
