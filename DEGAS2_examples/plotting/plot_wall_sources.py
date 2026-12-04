"""Wall-recycling sources (cases 5a, 5b): where the UEDGE boundary ion flux goes on the wall.

    python plotting/plot_wall_sources.py <case> [--show] [--format png] [--outdir DIR]

Reads <case>/input/wall_source_map.txt and wall_source_{outer,pfr}.in (written by
tools/make_wall_sources.py) and the DEGAS2 sectors in output/dg.nc. Writes
wall_sources.<fmt>: (a) whole geometry, (b) divertor, (c) private-flux region close up
(dots: ends of the wall segments). The UEDGE boundary faces are
coloured by their D+ current, the wall segments by the current they receive (both per
metre of length, so the two can be compared); thin grey lines join the end nodes of
every UEDGE face to the point where they land on the wall.
"""
import sys

from _common import parser, setup, dg_keyword, save

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm
import degas2py as d2
from degas2py.readers import _nc_vars


def read_source_file(fname):
    """{label: values} of a defineback row-format source file."""
    out, cur = {}, None
    for l in fname.read_text().split('\n'):
        t = l.split('#')[0].split()
        if not t:
            continue
        try:
            vals = [float(x) for x in t]
        except ValueError:
            cur = t[0]
            out[cur] = []
            continue
        out[cur] += vals
    return out


def main():
    p = parser(__doc__)
    args = p.parse_args()
    case = setup(args)
    mapf = case / 'input/wall_source_map.txt'
    if not mapf.exists():
        sys.exit(f'{mapf} not found: run tools/make_wall_sources.py first')
    nx, ny, rm, zm = d2.read_uedge_mesh(case.parent / 'uedgeInfo/uedata.u')
    v = _nc_vars(case / 'output/dg.nc', ['strata', 'sector_strata_segment', 'sector_points',
                                         'plasma_sector', 'vacuum_sector'])
    ok = set()
    for k in ('plasma_sector', 'vacuum_sector'):
        ok |= {int(s) for s in np.ravel(v[k]) if 0 < s < 2000000000}

    # wall segments with a source: current per metre
    wseg, wval = [], []
    for region in ('outer', 'pfr'):
        src = read_source_file(case / f'input/wall_source_{region}.in')
        cur = {(int(a), int(b)): f for a, b, f in zip(src['stratum'], src['segment'], src['F'])}
        for s in ok:
            key = (int(v['strata'][s]), int(v['sector_strata_segment'][s]))
            if key in cur:
                pa = v['sector_points'][s, 0, [0, 2]]
                pb = v['sector_points'][s, 1, [0, 2]]
                wseg.append([pa, pb])
                wval.append(cur[key] / max(np.hypot(*(pb - pa)), 1e-9))
    # UEDGE faces: current per metre, and projection lines
    fseg, fval, links = [], [], []
    for l in mapf.read_text().split('\n'):
        t = l.split()
        if not t or t[0].startswith('#'):
            continue
        region, ix, cur = t[0], int(t[1]), float(t[2])
        c = ix - 1
        if region == 'outer':
            a = (rm[c, -1, 3], zm[c, -1, 3]); b = (rm[c, -1, 4], zm[c, -1, 4])
        else:
            a = (rm[c, 0, 1], zm[c, 0, 1]); b = (rm[c, 0, 2], zm[c, 0, 2])
        qa, qb = (float(t[5]), float(t[6])), (float(t[7]), float(t[8]))
        if cur > 0:
            fseg.append([a, b])
            fval.append(cur / np.hypot(b[0] - a[0], b[1] - a[1]))
        links += [[a, qa], [b, qb]]
    vals = np.array(fval + wval)
    norm = LogNorm(vals[vals > 0].min(), vals.max())

    walls = d2.read_walls(dg_keyword(case, 'wallfile'))
    fig, axs = plt.subplots(1, 3, figsize=(14, 5.6), gridspec_kw=dict(width_ratios=[1, 1.25, 1.25]))
    for ax in axs:
        for c in range(nx):                         # light UEDGE mesh outline
            for iy in (0, ny - 1):
                ax.plot(rm[c, iy, [1, 2, 4, 3, 1]], zm[c, iy, [1, 2, 4, 3, 1]],
                        color='0.85', lw=0.3)
        for R, Z in walls:
            ax.plot(R, Z, color='k', lw=0.6)
        ax.add_collection(LineCollection(links, colors='0.55', linewidths=0.4))
        lc = LineCollection(wseg, array=np.array(wval), cmap='plasma', norm=norm, linewidths=4)
        ax.add_collection(lc)
        ax.add_collection(LineCollection(fseg, array=np.array(fval), cmap='plasma', norm=norm,
                                         linewidths=2.5))
        ax.set_aspect('equal')
        d2.plotting.label_rz(ax)
    pad = 0.05
    axs[0].set_xlim(rm.min() - 0.2, rm.max() + 0.2)
    axs[0].set_ylim(zm.min() - 0.2, zm.max() + 0.2)
    xpt = (rm[0, 0, 1], zm[0, 0, 1])
    div = (zm < zm[13, 0, 2] + 0.25)
    axs[1].set_xlim(rm[div].min() - pad - 0.1, rm[div].max() + pad + 0.1)
    axs[1].set_ylim(zm.min() - pad - 0.1, zm[13, 0, 2] + 0.3)
    axs[1].set_ylabel('')
    # (c) PFR close up: UEDGE PFR boundary faces and the wall segments they land on
    pts = np.array([q for l in links[-2 * sum(1 for l in mapf.read_text().split('\n')
                                            if l.startswith('pfr')):] for q in l])
    if len(pts):
        lo, hi = pts.min(0), pts.max(0)
        m = 0.15 * max(hi - lo)
        axs[2].set_xlim(lo[0] - m, hi[0] + m)
        axs[2].set_ylim(lo[1] - m, hi[1] + m)
    ends = np.array([q for sg in wseg for q in sg])
    for ax in axs[1:]:
        ax.plot(ends[:, 0], ends[:, 1], 'k.', ms=2.5)
    axs[2].set_ylabel('')
    axs[0].set_title('(a) UEDGE boundary faces -> wall segments', fontsize=10)
    axs[1].set_title('(b) divertor', fontsize=10)
    axs[2].set_title('(c) private-flux region', fontsize=10)
    fig.colorbar(lc, ax=axs.tolist(), shrink=0.7, pad=0.02,
                 label='D$^+$ current per length (s$^{-1}$ m$^{-1}$), faces and wall')
    tot = {}
    for region in ('outer', 'pfr'):
        tot[region] = sum(read_source_file(case / f'input/wall_source_{region}.in')['F'])
    fig.suptitle(f'{case.name}: wall recycling sources, outer {tot["outer"]:.2e} s$^{{-1}}$, '
                 f'PFR {tot["pfr"]:.2e} s$^{{-1}}$', fontsize=10, y=0.9)
    del xpt
    save(fig, case, 'wall_sources', args)
    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
