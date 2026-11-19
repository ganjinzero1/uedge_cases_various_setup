"""Assemble the VNM transport matrices from the outputbrowser exit-current files.

    python scripts/exit_matrix.py [--tallies tallies] [--out output/transport_matrix.h5]

Datasets (normalised by the source strength of each group, from the db.in used):
    Mat_D0[i, j]  D atoms launched from boundary segment i+2 that return as D through j+2
    Mat_D2[i, j]  ... that return as D2 (molecules per launched atom)
    Mat_Dtot      Mat_D0 + 2*Mat_D2 (rows sum to 1 for a fully recycling wall)
    Mat           = Mat_D0 (dataset name read by UEDGE's VNM; unchanged from before)
See pylib/degas2py/vnm.py.
"""
import argparse
import sys
from pathlib import Path

CASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(CASE.parent / 'pylib'))
from degas2py import vnm  # noqa: E402

FIRST_SEG = 2

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--tallies', default=str(CASE / 'tallies'))
    p.add_argument('--out', default=str(CASE / 'output/transport_matrix.h5'))
    a = p.parse_args()
    dbin = CASE / 'output/inputs_used/db.in'          # the db.in the run actually used
    dbin = dbin if dbin.exists() else CASE / 'input/db.in'
    S = vnm.source_strengths(dbin)
    M = vnm.exit_matrices(a.tallies, S, first_segment=FIRST_SEG)
    vnm.write_h5(a.out, M)
    n = len(S)
    r0, rt = M['Mat_D0'].sum(1), M['Mat_Dtot'].sum(1)
    print(f'{a.out}: {n}x{n}, row sums D->D {r0.min():.4f}..{r0.max():.4f}, '
          f'total (D + 2 D2) {rt.min():.4f}..{rt.max():.4f}')
