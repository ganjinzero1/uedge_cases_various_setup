"""Compare the neutral densities of two cases on their common UEDGE grid.

    python plotting/plot_compare.py <caseA> <caseB> [--species D D2] [--decades 5]
                                    [--show] [--format png] [--outdir DIR]

Default use: 1_uedge_novacuum vs 2_uedge_vacuum (same plasma and sources, without and
with vacuum regions). Both cases need a 'neutral density' tally file. Only the cells of
the UEDGE mesh are compared (cells outside it exist in one case only).

Writes compare_<caseB>_<species>.<fmt> (or --name) into caseA's figures/ (or --outdir): density of
A, density of B (same colour scale) and the ratio B / A (densities below the colour
scale are set to its minimum first, so the ratio is defined everywhere).
"""
import argparse
import sys
from pathlib import Path

import _common  # noqa: F401  (puts pylib on the path)
from _common import save, find_tally

import numpy as np
import matplotlib
import degas2py as d2
from degas2py import plotting as dp

NAMES = {'D': r'$n_D$', 'D2': r'$n_{D_2}$'}


def uedge_cells(case):
    cells = [c for c in d2.read_polygons(case / 'output/polygons.nc') if c.UedgeGrid]
    return {c.zone: c for c in cells}


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('caseA')
    p.add_argument('caseB')
    p.add_argument('--species', nargs='+', default=['D', 'D2'])
    p.add_argument('--decades', type=float, default=5, help='density colour range')
    p.add_argument('--show', action='store_true')
    p.add_argument('--format', default='png')
    p.add_argument('--outdir', default=None)
    p.add_argument('--dpi', type=float, default=200)
    p.add_argument('--name', default=None,
                   help='figure name prefix (default compare_<caseB>)')
    args = p.parse_args()
    if not args.show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    A, B = Path(args.caseA).resolve(), Path(args.caseB).resolve()
    ca, cb = uedge_cells(A), uedge_cells(B)
    if set(ca) != set(cb) or not all(np.allclose(ca[z].outline, cb[z].outline) for z in ca):
        sys.exit('the two cases do not have the same UEDGE mesh zones')
    zones = sorted(ca)
    cells = [ca[z] for z in zones]
    ta, tb = (find_tally(c, 'neutral density') for c in (A, B))
    if not (ta and tb):
        sys.exit('both cases need a neutral density tally file (run them first)')
    ta, tb = d2.read_tally(ta), d2.read_tally(tb)
    _, _, rm, zm = d2.read_uedge_mesh(A.parent / 'uedgeInfo/uedata.u')

    for sp in args.species:
        va = ta.zone_values(sp)[np.array(zones) - 1]
        vb = tb.zone_values(sp)[np.array(zones) - 1]
        vmax = max(np.nanmax(va), np.nanmax(vb))
        vmin = vmax / 10 ** args.decades
        # densities floored at the bottom of the colour scale, so that the ratio is also
        # defined where one case has no neutrals at all
        ratio = np.fmax(vb, vmin) / np.fmax(va, vmin)
        fig, ax = plt.subplots(1, 3, figsize=(10, 5), sharex=True, sharey=True)
        for a, v, c in zip(ax[:2], (va, vb), (A, B)):
            pc = dp.cell_patches(a, cells, np.clip(v, vmin, None), log=True,
                                 vmin=vmin, vmax=vmax)
            a.set_title(f'{NAMES.get(sp, sp)}\n{c.name}', fontsize=8)
        fig.colorbar(pc, ax=ax[:2].tolist(), shrink=0.7, label=r'm$^{-3}$', pad=0.02)
        rc = dp.cell_patches(ax[2], cells, ratio, log=True, cmap='RdBu_r',
                             vmin=0.1, vmax=10)
        ax[2].set_title(f'ratio  {B.name}\n/ {A.name}', fontsize=8)
        fig.colorbar(rc, ax=ax[2], shrink=0.7, pad=0.02, extend='both')
        for i, a in enumerate(ax):
            a.set_xlim(rm.min() - 0.05, rm.max() + 0.05)
            a.set_ylim(zm.min() - 0.05, zm.max() + 0.05)
            dp.label_rz(a, ylabel=i == 0)
        both = (va > vmin) & (vb > vmin)
        print(f'{sp}: median ratio {B.name}/{A.name} = {np.median(ratio[both]):.2f} '
              f'({both.sum()} cells with neutrals in both); only in {B.name}: '
              f'{((vb > vmin) & ~(va > vmin)).sum()} cells, only in {A.name}: '
              f'{((va > vmin) & ~(vb > vmin)).sum()} cells')
        out = argparse.Namespace(format=args.format, outdir=args.outdir, dpi=args.dpi)
        save(fig, A, f'{args.name or "compare_" + B.name}_{sp}', out)
    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
