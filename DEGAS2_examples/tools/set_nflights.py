"""Change the number of Monte-Carlo flights per source group in a case's output/bk.nc.

    python tools/set_nflights.py <case> N [--groups 1 2 ...]
    python tools/set_nflights.py <case>              # only print the current numbers

Needed for cases 1 and 2: there the target-recycling source groups are created by
uedgeback inside defineback with a fixed 100 flights each, and db.in has no keyword to
change that. So run the background step, raise the number here, then continue:

    tools/run_degas2.sh 2_uedge_vacuum datasetup problemsetup geometry background
    python3 tools/set_nflights.py 2_uedge_vacuum 10000
    tools/run_degas2.sh 2_uedge_vacuum tallysetup flighttest browse

(Rerunning the background step resets the numbers.) For sources defined in db.in
(e.g. the VNM cases) set source_nflights there instead
(scripts/make_vnm_inputs.py --nflights N).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('case')
    p.add_argument('n', type=int, nargs='?', help='flights per group')
    p.add_argument('--groups', type=int, nargs='+', help='source groups (1-based; default all)')
    a = p.parse_args()
    bk = Path(a.case) / 'output/bk.nc'
    if not bk.exists():
        sys.exit(f'{bk} not found: run the background step first')
    with netcdf_file(bk, 'a' if a.n else 'r', mmap=False) as f:
        v = f.variables['source_num_flights']
        old = np.array(v[:]).copy()
        if a.n:
            idx = np.arange(len(old)) if not a.groups else np.array(a.groups) - 1
            new = old.copy()
            new[idx] = a.n
            v[:] = new
            print(f'{bk}: flights per group {old.tolist()} -> {new.tolist()}')
        else:
            print(f'{bk}: flights per group {old.tolist()}')


if __name__ == '__main__':
    main()
