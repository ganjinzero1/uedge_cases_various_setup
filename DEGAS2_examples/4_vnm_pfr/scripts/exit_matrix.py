"""Assemble the VNM matrices of 4_vnm_pfr (outer wall + PFR) from the exit tallies.

    python scripts/exit_matrix.py [--tallies tallies] [--out output/transport_matrix.h5]

Rows = source face, columns = receiving face, normalised by the source strength.
  outer wall (54x54, columns/rows = UEDGE ix 1..nx), same names as 3_vnm:
      Mat_D0, Mat_D2, Mat_Dtot (= D0 + 2 D2), Mat (= Mat_D0)
  PFR (24x24, rows/columns = UEDGE ix 1..ixpt1, ixpt2+1..nx):
      Mat_pf_D0, Mat_pf_D2, Mat_pf_Dtot
Checks: no flux between the two regions (they are separated by the targets and the
UEDGE domain), and all launched atoms leave through the UEDGE boundary.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

CASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(CASE.parent / 'pylib'))
from degas2py import vnm  # noqa: E402


def read_segments():
    rows = [l.split() for l in (CASE / 'input/segments.txt').read_text().split('\n')
            if l.strip() and not l.startswith('#')]
    out = {'sol': ([], []), 'pfr': ([], [])}
    for g, region, ix, seg in rows:
        out[region][0].append(int(g))
        out[region][1].append(int(seg))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--tallies', default=str(CASE / 'tallies'))
    p.add_argument('--out', default=str(CASE / 'output/transport_matrix.h5'))
    a = p.parse_args()
    dbin = CASE / 'output/inputs_used/db.in'
    dbin = dbin if dbin.exists() else CASE / 'input/db.in'
    S = vnm.source_strengths(dbin)
    seg = read_segments()
    (gs, ss), (gp, sp) = seg['sol'], seg['pfr']
    sol = vnm.block_matrices(a.tallies, S, gs, ss)
    pfr = vnm.block_matrices(a.tallies, S, gp, sp)
    cross = max(vnm.block_matrices(a.tallies, S, gs, sp)['Mat_Dtot'].max(),
                vnm.block_matrices(a.tallies, S, gp, ss)['Mat_Dtot'].max())
    total = vnm.exit_totals(a.tallies, S, gs + gp)

    import h5py
    with h5py.File(a.out, 'w') as f:
        for prefix, M, what in (('Mat', sol, 'outer wall'), ('Mat_pf', pfr, 'PFR')):
            for k, v in M.items():
                name = k.replace('Mat', prefix)
                d = f.create_dataset(name, data=v)
                d.attrs['description'] = (f'{what}: {vnm.DESCRIPTIONS[k]} ({v.shape[0]}x'
                                          f'{v.shape[1]}); row = source, column = receiving')
        d = f.create_dataset('Mat', data=sol['Mat_D0'])
        d.attrs['description'] = vnm.DESCRIPTIONS['Mat']
    for name, M in (('outer wall', sol), ('PFR', pfr)):
        r = M['Mat_Dtot'].sum(1)
        print(f'{name}: {M["Mat_D0"].shape[0]}x{M["Mat_D0"].shape[1]}, row sums D + 2 D2 '
              f'{r.min():.4f}..{r.max():.4f}')
    print(f'largest outer-wall <-> PFR element: {cross:.3g} (must be 0); '
          f'total return per group {total.min():.4f}..{total.max():.4f}')
    print('wrote', a.out)
    return 0 if cross == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
