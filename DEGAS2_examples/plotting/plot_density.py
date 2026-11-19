"""2-D maps of the neutral densities (atoms, molecules, ...) of a run.

    python plotting/plot_density.py <case> [--species D D2] [--source tally|density.out]
                                    [--vmin 1e14] [--vmax V] [--show] [--format png]

Writes <case>/figures/density_<species>.<fmt> (and pressure_<species> with
--pressure, density.out only).
  --source tally        the 'neutral density' outputbrowser file (default if one exists;
                        found by its title, in <case>/tallies or <case>)
  --source density.out  flighttest's density.out (plasma zones only; also pressure;
                        default otherwise, e.g. 3_vnm which writes no density tally)
Both give the same densities (checked). Replaces plot_density_halo.py.
"""
from _common import parser, setup, dg_keyword, save, find_tally

import numpy as np
import matplotlib.pyplot as plt
import degas2py as d2
from degas2py import plotting as dp

NAMES = {'D': r'$n_{D}$ (atoms)', 'D2': r'$n_{D_2}$ (molecules)', 'D2+': r'$n_{D_2^+}$'}


def test_species(case):
    """Test species in the order of the TEST section of the problem input."""
    lines = [l.split('#')[0].strip() for l in (case / 'input/pr.input').read_text().split('\n')]
    lines = [l for l in lines if l]
    return lines[lines.index('TEST') + 1].split()


def main():
    p = parser(__doc__)
    p.add_argument('--species', nargs='+', default=['D', 'D2'])
    p.add_argument('--source', choices=['tally', 'density.out'], default=None,
                   help='default: tally if tallies/neutral_density exists, else density.out')
    p.add_argument('--pressure', action='store_true')
    p.add_argument('--vmin', type=float, default=None, help='default: max/1e6')
    p.add_argument('--vmax', type=float, default=None)
    args = p.parse_args()
    case = setup(args)
    cells = d2.read_polygons(case / 'output/polygons.nc')
    zt = d2.read_zone_types(case / 'output/dg.nc')
    cells = [c for c in cells if zt[c.zone - 1] == d2.readers.ZN_PLASMA]
    walls = d2.read_walls(dg_keyword(case, 'wallfile'))
    _, _, rm, zm = d2.read_uedge_mesh(dg_keyword(case, 'uedge_mesh') or case.parent / 'uedgeInfo/uedata.u')
    bR, bZ = d2.uedge_outer_boundary(rm, zm)

    tally = find_tally(case, 'neutral density')
    source = args.source or ('tally' if tally else 'density.out')
    if source == 'tally' and not tally:
        raise SystemExit(f'{case}: no outputbrowser file with the neutral density tally')
    print('density from', tally if source == 'tally' else case / 'density.out')
    maps = {}
    if source == 'tally':
        t = d2.read_tally(tally)
        for sp in args.species:
            maps[f'density_{sp}'] = (NAMES.get(sp, sp) + r' (m$^{-3}$)',
                                     t.zone_values(sp)[[c.zone - 1 for c in cells]])
    else:
        d2.read_density_out(cells, case / 'density.out', case / 'output/dg.nc')
        test = [s for s in test_species(case) if s != '0']  # density.out skips test sp. "0"
        for sp in args.species:
            k = test.index(sp)
            maps[f'density_{sp}'] = (NAMES.get(sp, sp) + r' (m$^{-3}$)',
                                     np.array([c.ng[k] for c in cells]))
            if args.pressure:
                maps[f'pressure_{sp}'] = (f'pressure {sp} (Pa)',
                                          np.array([c.pg[k] for c in cells]))

    for name, (title, v) in maps.items():
        if not np.nanmax(v, initial=0) > 0:
            print(f'skipped {name}: no positive values (species not present in this run)')
            continue
        fig, ax = plt.subplots(figsize=(4, 5.5))
        vmax = args.vmax or np.nanmax(v)
        vmin = args.vmin or vmax / 1e6
        pc = dp.cell_patches(ax, cells, np.clip(v, vmin, None), log=True, vmin=vmin, vmax=vmax)
        for R, Z in walls:
            dp.wall(ax, R, Z, closed=len(walls) == 1, color='k', lw=0.8)
        ax.plot(bR, bZ, color='w', ls='--', lw=1.2)
        fig.colorbar(pc, ax=ax, shrink=0.7)
        ax.set_title(title)
        dp.label_rz(ax)
        save(fig, case, name, args)
    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
