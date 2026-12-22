# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Draw the channel-prediction figure or its relief supplement."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

from .figure import build
from .scenarios import RUNS_ENV
from .summary import enrichment_report, regime_table


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="eikonal", description=__doc__)
    parser.add_argument("out", type=Path, help="image file to write")
    parser.add_argument("--runs", type=Path, default=None,
                        help=f"directory holding the run directories; default ${RUNS_ENV}")
    parser.add_argument("--refresh", action="store_true",
                        help="recompute the cached figure inputs")
    parser.add_argument("--supplement", action="store_true",
                        help="draw the relief figure of the sphere run instead")
    args = parser.parse_args(argv)

    if args.runs is not None:
        os.environ[RUNS_ENV] = str(args.runs)
    if args.supplement:
        from .supplement import build as build_supplement
        print(build_supplement(args.out, refresh=args.refresh))
    else:
        print(build(args.out, refresh=args.refresh))
        print(enrichment_report(regime_table()))


if __name__ == "__main__":
    main()
