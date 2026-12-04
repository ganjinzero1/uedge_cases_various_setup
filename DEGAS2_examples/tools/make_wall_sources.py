"""Turn the UEDGE wall fluxes into DEGAS2 plate (wall-recycling) sources.

    python tools/make_wall_sources.py <case> [--nflights 100] [--scale 1.0]
                                      [--direction normal|radial]
                                      [--crossings overlap|order]
                                      [--table uedgeInfo/uedge_wall_fluxes.txt]

Run after the geometry step (needs <case>/output/dg.nc and polygons.nc):

    tools/run_degas2.sh <case> datasetup problemsetup geometry
    python3 tools/make_wall_sources.py <case>
    tools/run_degas2.sh <case> background tallysetup flighttest browse

Input: the table written by tools/uedge_wall_fluxes.py (the UEDGE D+ current through
every outer-boundary and PFR-boundary face). Writes into <case>/input/:

  wall_source_outer.in, wall_source_pfr.in
        defineback source files, row format: stratum, segment, F (incident D+ current,
        1/s), T(1) = Te, T(2) = Ti (eV) and V_PAR = sound speed (m/s). With T(1), T(2)
        and V_PAR given, defineback computes the sheath energy of the incident ions from
        these UEDGE values instead of the plasma of the cell next to the wall.
  wall_source_map.txt
        which UEDGE face sends how much current to which wall segment (for checks and
        plotting/plot_wall_sources.py).
  db.in
        plasma_file line (target plates + recombination are added automatically by
        uedgeback) followed by two plate source groups, outer wall and PFR wall.

How the UEDGE faces are put on the wall (the same code for both kinds of geometry):

  1. Candidate segments are the source-capable DEGAS2 sectors (plasma or vacuum side)
     of the solid polygons, without the target faces (those already carry the
     UEDGE target sources). Connected sectors form wall chains; each UEDGE boundary
     (outer, PFR) uses the chain closest to it.
  2. Each end node of a UEDGE face is moved away from the plasma until it meets the
     chain: by default along the outward normal of the UEDGE boundary (perpendicular to
     the flux surface, i.e. the direction of cross-field transport), averaged over the
     two faces that share the node so that neighbouring faces stay contiguous on the
     wall. --direction radial uses the UEDGE radial grid line through the node instead;
     in the small PFR of this mesh those lines fan out from the X-point and send the
     inner-leg flux to the outer side, so normal is the default. A node that already
     lies on the chain stays where it is.
     Where the boundary bends and the wall is far away, the node lines can cross
     (here: the PFR next to the X-point), and some faces land in reversed order.
     --crossings overlap (default) keeps the landing points as they are: a reversed
     face uses the stretch between its two points all the same, and overlapping faces
     add up on the wall. --crossings order forces the landing points to follow the
     node order along the chain (running maximum of the position along the chain): a
     node that would land behind its predecessor is put on the predecessor's point,
     so faces never overlap (a squeezed face gets zero length and goes to one segment).
  3. The face current is spread uniformly over the stretch of chain between the two
     projected nodes and summed per (stratum, segment). Totals are conserved exactly.

  If the wall is the UEDGE boundary itself (5a_uedge_novacuum_wallrecyc, like the FNSF
  inputs of M. Rensink), step 2 changes nothing and every face goes to its own segment.
  With a vacuum region (5b_uedge_vacuum_wallrecyc) it maps the faces onto the vessel and
  PF walls. plotting/plot_wall_sources.py shows the result.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'pylib'))
import degas2py as d2                                   # noqa: E402
from degas2py.readers import _nc_vars, UEDGE_STRATUM    # noqa: E402

FILL = 2000000000
EPS = 1e-7


# --------------------------------------------------------------------------- inputs
def read_table(fname):
    rows = []
    for l in Path(fname).read_text().split('\n'):
        t = l.split()
        if not t or t[0].startswith('#'):
            continue
        rows.append(dict(region=t[0], ix=int(t[1]), R1=float(t[2]), Z1=float(t[3]),
                         R2=float(t[4]), Z2=float(t[5]), fniy=float(t[6]),
                         cur=float(t[7]), te=float(t[8]), ti=float(t[9]), ni=float(t[10]),
                         cs=float(t[11])))
    return rows


def wall_sectors(case, rm, zm):
    """Source-capable sectors on solid polygons, minus the UEDGE target faces.
    Returns list of dict(sector, stratum, segment, p0, p1)."""
    v = _nc_vars(case / 'output/dg.nc', ['strata', 'sector_strata_segment', 'sector_points',
                                         'plasma_sector', 'vacuum_sector', 'zone_type'])
    ok = set()
    for k in ('plasma_sector', 'vacuum_sector'):
        ok |= {int(s) for s in np.ravel(v[k]) if 0 < s < FILL}
    zt = v['zone_type'].astype(int)
    solid = {c.stratum for c in d2.read_polygons(case / 'output/polygons.nc')
             if c.stratum != UEDGE_STRATUM and zt[c.zone - 1] == d2.readers.ZN_SOLID}
    # UEDGE target nodes (ix = 0 and ix = nx node columns)
    tnodes = np.r_[np.c_[rm[0, :, 1], zm[0, :, 1]], [[rm[0, -1, 3], zm[0, -1, 3]]],
                   np.c_[rm[-1, :, 2], zm[-1, :, 2]], [[rm[-1, -1, 4], zm[-1, -1, 4]]]]

    def on_target(p):
        return np.min(np.hypot(*(tnodes - p).T)) < 1e-6

    out = []
    for s in sorted(ok):
        st = int(v['strata'][s])
        if st not in solid:
            continue
        p0 = v['sector_points'][s, 0, [0, 2]].astype(float)
        p1 = v['sector_points'][s, 1, [0, 2]].astype(float)
        if on_target(p0) and on_target(p1):
            continue
        out.append(dict(sector=s, stratum=st, segment=int(v['sector_strata_segment'][s]),
                        p0=p0, p1=p1))
    return out


# --------------------------------------------------------------------------- chains
def chains(secs):
    """Group sectors into connected chains; each chain is ordered along its length.
    Returns list of (list of sector dicts, ordered points (n+1, 2))."""
    key = lambda p: (round(p[0] / EPS), round(p[1] / EPS))   # noqa: E731
    nodes = {}
    for i, s in enumerate(secs):
        for p in (s['p0'], s['p1']):
            nodes.setdefault(key(p), []).append(i)
    seen, out = set(), []
    for start in range(len(secs)):
        if start in seen:
            continue
        comp, todo = set(), [start]                 # connected component
        while todo:
            i = todo.pop()
            if i in comp:
                continue
            comp.add(i)
            for p in (secs[i]['p0'], secs[i]['p1']):
                todo += nodes[key(p)]
        seen |= comp
        deg = {}
        for i in comp:
            for p in (secs[i]['p0'], secs[i]['p1']):
                deg[key(p)] = deg.get(key(p), 0) + 1
        ends = [k for k, d in deg.items() if d == 1]
        cur = ends[0] if ends else key(secs[min(comp)]['p0'])
        pts, order, used = [], [], set()
        pts.append(np.array(cur, float) * EPS)
        while True:                                 # walk along the chain
            nxt = [i for i in nodes[cur] if i in comp and i not in used]
            if not nxt:
                break
            i = nxt[0]
            used.add(i)
            s = secs[i]
            far = s['p1'] if key(s['p0']) == cur else s['p0']
            order.append(s)
            pts.append(far)
            cur = key(far)
        if len(used) != len(comp):
            raise SystemExit('wall sectors do not form simple chains')
        pts[0] = order[0]['p0'] if key(order[0]['p0']) == key(pts[0]) else order[0]['p1']
        out.append((order, np.array(pts)))
    return out


def project(p, d, pts):
    """Arc-length position on the chain pts of the point p moved along direction d.
    Returns (s, distance moved)."""
    seg = np.diff(pts, axis=0)
    slen = np.hypot(*seg.T)
    s0 = np.r_[0, np.cumsum(slen)]
    # point already on the chain?
    t = np.clip(((p - pts[:-1]) * seg).sum(1) / slen ** 2, 0, 1)
    q = pts[:-1] + t[:, None] * seg
    dist = np.hypot(*(q - p).T)
    k = int(np.argmin(dist))
    if dist[k] < 1e-6:
        return s0[k] + t[k] * slen[k], 0.0
    # ray p + u d (u > 0) against every chain segment
    d = d / np.hypot(*d)
    best = None
    for k in range(len(seg)):
        A = np.array([[d[0], -seg[k, 0]], [d[1], -seg[k, 1]]])
        if abs(np.linalg.det(A)) < 1e-14:
            continue
        u, w = np.linalg.solve(A, pts[k] - p)
        if u > -1e-9 and -1e-9 <= w <= 1 + 1e-9 and (best is None or u < best[0]):
            best = (u, k, min(max(w, 0), 1))
    if best is None:                                # no hit: nearest point (reported)
        k = int(np.argmin(dist))
        return s0[k] + t[k] * slen[k], -dist[k]
    u, k, w = best
    return s0[k] + w * slen[k], u


def point_at(pts, s0, s):
    k = min(np.searchsorted(s0, s, side='right') - 1, len(pts) - 2)
    w = (s - s0[k]) / (s0[k + 1] - s0[k])
    return pts[k] + w * (pts[k + 1] - pts[k])


# --------------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('case')
    p.add_argument('--table', default=str(HERE.parent / 'uedgeInfo/uedge_wall_fluxes.txt'))
    p.add_argument('--nflights', type=int, default=100,
                   help='flights per wall source group (default 100, like the target groups)')
    p.add_argument('--scale', type=float, default=1.0,
                   help='multiply all wall currents (e.g. 0.5; 0 is not allowed, '
                        'remove the groups from db.in instead)')
    p.add_argument('--direction', choices=['normal', 'radial'], default='normal',
                   help='how UEDGE face end nodes are moved onto the wall: along the '
                        'outward normal of the boundary (default) or along the UEDGE '
                        'radial grid line')
    p.add_argument('--crossings', choices=['overlap', 'order'], default='overlap',
                   help='where node lines cross: keep the landing points and let the '
                        'faces overlap (default), or force the landing points into node '
                        'order along the wall')
    a = p.parse_args()
    case = Path(a.case).resolve()
    if not (case / 'output/dg.nc').exists():
        sys.exit(f'{case}/output/dg.nc not found: run the geometry step first')
    nx, ny, rm, zm = d2.read_uedge_mesh(case.parent / 'uedgeInfo/uedata.u')
    rows = read_table(a.table)

    # end nodes of the boundary face of UEDGE cell ix (from that cell's corners:
    # 1 SW, 2 SE, 3 NW, 4 NE) and the direction in which each node is moved
    def face_ends(region, ix):
        c = ix - 1
        P = lambda iy, k: np.array([rm[c, iy, k], zm[c, iy, k]])     # noqa: E731
        if region == 'outer':                       # north face; radial: 1->3, 2->4
            return (P(-1, 3), P(-1, 4)), (P(-1, 3) - P(-1, 1), P(-1, 4) - P(-1, 2)), P(-1, 0)
        return (P(0, 1), P(0, 2)), (P(0, 1) - P(0, 3), P(0, 2) - P(0, 4)), P(0, 0)

    def unit(x):
        return x / np.hypot(*x)

    def node_dirs(region, faces):
        """direction per (face, end): radial grid line, or the outward normal averaged
        over the faces that share the node (so neighbouring faces stay contiguous)."""
        out, normals = {}, {}
        for r in faces:
            (pa, pb), rad, ctr = face_ends(region, r['ix'])
            n = np.array([pb[1] - pa[1], pa[0] - pb[0]])
            if np.dot(n, (pa + pb) / 2 - ctr) < 0:  # point away from the cell centre
                n = -n
            n = unit(n)
            for e, q in enumerate((pa, pb)):
                out[r['ix'], e] = (q, unit(rad[e]))
                normals.setdefault((round(q[0] / EPS), round(q[1] / EPS)), []).append(n)
        if a.direction == 'normal':
            for k, (q, _) in out.items():
                out[k] = (q, unit(np.sum(normals[(round(q[0] / EPS), round(q[1] / EPS))],
                                         axis=0)))
        return out
    secs = wall_sectors(case, rm, zm)
    chs = chains(secs)
    lines_map = ['# UEDGE face -> DEGAS2 wall segment (tools/make_wall_sources.py)',
                 '# region ix face_current(1/s) dist1 dist2 (m, how far the two face end '
                 'nodes were moved) R1 Z1 R2 Z2 (m, where they land on the wall) '
                 'then stratum segment fraction, ...',
                 f'# direction {a.direction}, crossings {a.crossings}']
    summary, moved = [], []
    for region in ('outer', 'pfr'):
        faces = [r for r in rows if r['region'] == region]
        mids = np.array([[(r['R1'] + r['R2']) / 2, (r['Z1'] + r['Z2']) / 2] for r in faces])

        def mean_dist(ch):
            P = ch[1]
            return np.mean([np.min(np.hypot(*(P - m).T)) for m in mids])
        order, pts = min(chs, key=mean_dist)
        slen = np.hypot(*np.diff(pts, axis=0).T)
        s0 = np.r_[0, np.cumsum(slen)]
        dirs = node_dirs(region, faces)
        acc = {}                                    # (stratum, segment) -> sums
        far = []
        proj = []                                   # per face: [sa, sb], nodes
        for r in faces:
            (n1, d1), (n2, d2_) = dirs[r['ix'], 0], dirs[r['ix'], 1]
            if np.hypot(*(n1 - [r['R1'], r['Z1']])) > 1e-6 or \
               np.hypot(*(n2 - [r['R2'], r['Z2']])) > 1e-6:
                sys.exit(f'{region} face ix={r["ix"]}: table and uedata.u mesh differ')
            sa, ua = project(n1, d1, pts)
            sb, ub = project(n2, d2_, pts)
            if ua < 0 or ub < 0:
                print(f'  warning: {region} ix={r["ix"]}: radial line misses the wall, '
                      'nearest point used')
            proj.append([sa, sb, n1, n2])
        # node landing positions in boundary order: a0 b0 a1 b1 ... (b_i = a_i+1)
        seq = np.array([x for f in proj for x in f[:2]])
        back = int(np.sum(np.diff(seq) * np.sign(seq[-1] - seq[0]) < -1e-9))
        if a.crossings == 'order' and back:
            sgn = 1.0 if seq[-1] >= seq[0] else -1.0
            seq = sgn * np.maximum.accumulate(sgn * seq)
            for i, f in enumerate(proj):
                f[0], f[1] = seq[2 * i], seq[2 * i + 1]
        moved.append((region, back))
        for r, (sa, sb, n1, n2) in zip(faces, proj):
            ua = np.hypot(*(point_at(pts, s0, sa) - n1))
            ub = np.hypot(*(point_at(pts, s0, sb) - n2))
            far.append(max(ua, ub))
            cur = r['cur'] * a.scale
            lo, hi = sorted((sa, sb))
            if hi - lo < 1e-9:                      # both ends on the same point
                k = min(np.searchsorted(s0, lo, side='right') - 1, len(order) - 1)
                fr = {k: 1.0}
            else:
                ov = np.clip(np.minimum(s0[1:], hi) - np.maximum(s0[:-1], lo), 0, None)
                fr = {k: ov[k] / (hi - lo) for k in np.nonzero(ov > 0)[0]}
            parts = []
            for k, f in fr.items():
                key = (order[k]['stratum'], order[k]['segment'])
                c = acc.setdefault(key, dict(F=0.0, te=0.0, ti=0.0, cs=0.0,
                                             sector=order[k]['sector'], s=s0[k]))
                w = cur * f
                c['F'] += w
                for q in ('te', 'ti', 'cs'):
                    c[q] += w * r[q]
                parts.append(f'{key[0]} {key[1]} {f:.4f}')
            qa, qb = point_at(pts, s0, sa), point_at(pts, s0, sb)
            lines_map.append(f'{region} {r["ix"]} {cur:.4e} {abs(ua):.4f} {abs(ub):.4f} '
                             f'{qa[0]:.5f} {qa[1]:.5f} {qb[0]:.5f} {qb[1]:.5f}  '
                             + ', '.join(parts))
        segs = sorted((k for k in acc if acc[k]['F'] > 0), key=lambda k: acc[k]['s'])
        for k in segs:
            for q in ('te', 'ti', 'cs'):
                acc[k][q] /= acc[k]['F']
        write_source(case / f'input/wall_source_{region}.in', region, segs, acc, a)
        tot_in = sum(r['cur'] for r in faces) * a.scale
        tot_out = sum(acc[k]['F'] for k in segs)
        summary.append((region, len(faces), len(segs), tot_in, tot_out, max(far),
                        sorted({k[0] for k in segs})))
    (case / 'input/wall_source_map.txt').write_text('\n'.join(lines_map) + '\n')
    write_db(case / 'input/db.in', a)
    for region, nf, ns, ti_, to, fmax, strata in summary:
        print(f'{region:5s}: {nf} UEDGE faces -> {ns} wall segments (strata {strata}); '
              f'current {ti_:.4e} -> {to:.4e} 1/s; projection distance up to {fmax:.3f} m')
    for region, back in moved:
        if back:
            print(f'{region:5s}: {back} node(s) land behind the previous node (crossing '
                  f'node lines); --crossings {a.crossings}: '
                  + ('faces overlap there' if a.crossings == 'overlap'
                     else 'moved onto the previous landing point'))
    print(f'wrote {case.name}/input/wall_source_outer.in, wall_source_pfr.in, '
          'wall_source_map.txt, db.in')


def _block(label, vals, fmt):
    out = [label]
    for i in range(0, len(vals), 6):
        out.append('  ' + '  '.join(fmt.format(v) for v in vals[i:i + 6]))
    return out


def write_source(fname, region, segs, acc, a):
    where = ('UEDGE outer boundary (iy = ny)' if region == 'outer'
             else 'UEDGE PFR boundary (iy = 0)')
    L = [f'# Wall recycling source: D+ current through the {where}, put on the wall',
         '# segments by tools/make_wall_sources.py (see input/wall_source_map.txt).',
         f'# Table: {Path(a.table).name}; scale {a.scale}; projection {a.direction}.',
         '# F = incident D+ current (1/s, specify_current); T(1) = Te, T(2) = Ti (eV) and',
         '# V_PAR = sound speed (m/s) of the UEDGE boundary cells (current-weighted) give',
         '# the incident ion energy E = 3 Ti + (1/2 + phi_sheath) Te.', '#']
    L += _block('stratum', [k[0] for k in segs], '{:d}')
    L += _block('segment', [k[1] for k in segs], '{:d}')
    L += _block('F', [acc[k]['F'] for k in segs], '{:.5e}')
    L += _block('T(1)', [acc[k]['te'] for k in segs], '{:.5e}')
    L += _block('T(2)', [acc[k]['ti'] for k in segs], '{:.5e}')
    L += _block('V_PAR', [acc[k]['cs'] for k in segs], '{:.5e}')
    fname.write_text('\n'.join(L) + '\n')


def write_db(fname, a):
    grp = lambda region, what: f"""
# {what}
new_source_group
  source_type plate
  source_geom surface
  source_species D
  source_root_sp D+
  source_nflights {a.nflights}
  specify_current
  source_file ./input/wall_source_{region}.in row
end_source_group
"""  # noqa: E731
    fname.write_text(
        '# written by ../tools/make_wall_sources.py\n'
        '# plasma_file must come first: uedgeback then creates the two target-plate source\n'
        '# groups (1, 2); the recombination group is added after the groups below.\n'
        'plasma_file ./input/rb.in\n'
        + grp('outer', 'group 3: recycling of the UEDGE ion flux through the outer boundary')
        + grp('pfr', 'group 4: recycling of the UEDGE ion flux through the PFR boundary'))


if __name__ == '__main__':
    main()
