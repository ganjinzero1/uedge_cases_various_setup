"""VNM cases: neutral (D atom) density in the vacuum region.

    python plotting/plot_vnm_density.py <case> [--vmin V] [--decades 4]
                                        [--show] [--format png] [--outdir DIR]

Reads the density tallies that input/opscript writes (see scripts/make_vnm_inputs.py):
  tallies/neutral_density        all source groups together: every face of the UEDGE
                                 boundary emits D atoms at its source strength
  tallies/density_group_<g>      one source group = one emitting face

Writes
  vnm_density_D       density with all faces emitting
  vnm_density_faces   one panel per single-face file, on a common colour scale, with the
                      emitting face marked in magenta
The UEDGE domain (white, outlined) is an absorbing exit in these cases.
"""
import re

from _common import parser, setup, dg_keyword, save, tally_dir

import numpy as np
import matplotlib.pyplot as plt
import degas2py as d2
from degas2py import plotting as dp


def sci(x):
    """1e+20 -> '1e20'."""
    return f'{x:.0e}'.replace('e+', 'e')


def read_segments(case):
    """group -> (region, UEDGE ix), from input/segments.txt."""
    out = {}
    for l in (case / 'input/segments.txt').read_text().split('\n'):
        t = l.split()
        if t and t[0].isdigit():
            out[int(t[0])] = (t[1], int(t[2]))
    return out


def face_xy(region, ix, rm, zm):
    """End points of the boundary face of UEDGE cell ix (1-based): outer boundary
    ('sol', north face) or PFR boundary ('pfr', south face)."""
    c = ix - 1
    if region == 'sol':
        k = (3, 4)
        iy = -1
    else:
        k = (1, 2)
        iy = 0
    return [rm[c, iy, k[0]], rm[c, iy, k[1]]], [zm[c, iy, k[0]], zm[c, iy, k[1]]]


def domain_outline(rm, zm):
    """Boundary faces of the UEDGE domain (outer, PFR + core, targets) as segments."""
    seg = lambda c, iy, k1, k2: [(rm[c, iy, k1], zm[c, iy, k1]),    # noqa: E731
                                 (rm[c, iy, k2], zm[c, iy, k2])]
    nx, ny = rm.shape[:2]
    out = [seg(c, -1, 3, 4) for c in range(nx)] + [seg(c, 0, 1, 2) for c in range(nx)]
    out += [seg(0, iy, 1, 3) for iy in range(ny)] + [seg(-1, iy, 2, 4) for iy in range(ny)]
    return out


def draw_frame(ax, g):
    from matplotlib.collections import LineCollection
    for R, Z in g['walls']:
        dp.wall(ax, R, Z, closed=False, color='k', lw=0.6)
    ax.add_collection(LineCollection(g['outline'], colors='k', linewidths=0.8))


def density_map(ax, g, values, vmin, vmax):
    pc = dp.cell_patches(ax, g['cells'], np.clip(values, vmin, None), log=True,
                         vmin=vmin, vmax=vmax)
    draw_frame(ax, g)
    dp.label_rz(ax)
    return pc


def main():
    p = parser(__doc__)
    p.add_argument('--vmin', type=float, default=None,
                   help='lower end of the colour scale (default: max / 10^decades)')
    p.add_argument('--decades', type=float, default=4)
    args = p.parse_args()
    case = setup(args)
    tdir = tally_dir(case)
    if not (tdir / 'neutral_density').exists():
        raise SystemExit(f'{tdir}/neutral_density not found: regenerate the inputs '
                         '(scripts/make_vnm_inputs.py) and rerun the case')
    zt = d2.read_zone_types(case / 'output/dg.nc')
    cells = [c for c in d2.read_polygons(case / 'output/polygons.nc')
             if zt[c.zone - 1] in (d2.readers.ZN_PLASMA, d2.readers.ZN_VACUUM)]
    _, _, rm, zm = d2.read_uedge_mesh(case.parent / 'uedgeInfo/uedata.u')
    g = dict(cells=cells, rm=rm, zm=zm, walls=d2.read_walls(dg_keyword(case, 'wallfile')),
             outline=domain_outline(rm, zm))
    strength = d2.vnm.source_strengths(case / 'input/db.in')
    segs = read_segments(case)

    def values(f):
        v = d2.read_tally(f).zone_values('D')
        return np.array([v[c.zone - 1] if c.zone <= len(v) else np.nan for c in cells])

    # --- all faces emitting
    v = values(tdir / 'neutral_density')
    vmax = np.nanmax(v)
    vmin = args.vmin or vmax / 10 ** args.decades
    fig, ax = plt.subplots(figsize=(4, 5.5))
    pc = density_map(ax, g, v, vmin, vmax)
    fig.colorbar(pc, ax=ax, shrink=0.7, label=r'$n_D$ (m$^{-3}$)')
    ax.set_title(f'D atoms, all {len(strength)} faces emitting\n'
                 f'({sci(strength[0])} D/s each)', fontsize=10)
    save(fig, case, 'vnm_density_D', args)

    # --- single emitting faces
    files = sorted(tdir.glob('density_group_*'), key=lambda f: int(f.name.split('_')[-1]))
    if files:
        vals = [values(f) for f in files]
        vmax = max(np.nanmax(v) for v in vals)
        vmin = args.vmin or vmax / 10 ** args.decades
        n = len(files)
        ncol = n if n <= 4 else 3
        nrow = -(-n // ncol)
        fig, axs = plt.subplots(nrow, ncol, figsize=(3.3 * ncol, 4.6 * nrow), squeeze=False,
                                sharex=True, sharey=True)
        for a, f, v in zip(axs.flat, files, vals):
            gnum = int(re.search(r'(\d+)$', f.name).group(1))
            region, ix = segs[gnum]
            pc = density_map(a, g, v, vmin, vmax)
            R, Z = face_xy(region, ix, rm, zm)
            a.plot(R, Z, color='m', lw=4, solid_capstyle='round')
            where = 'outer boundary' if region == 'sol' else 'PFR boundary'
            a.set_title(f'{where}, ix = {ix}\n(group {gnum})', fontsize=9)
        for a in axs.flat[n:]:
            a.set_visible(False)
        for a in axs[:, 1:].flat:
            a.set_ylabel('')
        fig.colorbar(pc, ax=axs.ravel().tolist(), shrink=0.6,
                     label=fr'$n_D$ (m$^{{-3}}$) per {sci(strength[0])} D/s')
        save(fig, case, 'vnm_density_faces', args)
    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
