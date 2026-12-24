# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""First checkpoint with a stable pattern (SI Sec. S5) for every tile of main text Fig. 2(A), and whether the pattern is
stable at the last one.

    python stable_patterns.py
"""

import regime as rg
from eikonal import minkowski as mk
from regime import rd


def main():
    load = rg.intact_load()
    unstable = []
    for capacitance in rd.CAPACITANCES:
        for rate in rd.RATES:
            run = rg.RUNS / rd.tile_run(capacitance, rate)
            window = mk.window(mk.record(run)["parameters"], rg.loading_time(capacitance, load))
            times, table = mk.series(run)
            stop = mk.first_stable(times, table, window, rg.RAMP)
            at_end = mk.is_stable(times, table, len(times) - 1, window, rg.RAMP)
            print(f"C = {capacitance:<6g} k_g = {rate:<5g} t_* = {window:8.1f} end = {times[-1]:8.1f} "
                  + (f"first stable at t = {times[stop]:.8g}, " if stop is not None else "never stable, ")
                  + ("stable at the end" if at_end else "not stable at the end"))
            if not at_end:
                unstable.append(run.name)
    total = len(rd.CAPACITANCES) * len(rd.RATES)
    print(f"{total - len(unstable)} of {total} tiles stable at their end")
    if unstable:
        print("not stable at the end:", *unstable)


if __name__ == "__main__":
    main()
