"""Generate the DEGAS2 inputs for 4_vnm_pfr (VNM: outer wall + private-flux region).

    python scripts/make_vnm_inputs.py [--nflights N] [--strength S]

Geometry (all coordinates from ../uedgeInfo/uedata.u and ../uedgeInfo/vesselwall):
  wall 1  vessel wall points 0..174 + UEDGE outer boundary (reversed) + closing point
          (identical to the wall file of 3_vnm)
  wall 2  inner target (top -> bottom), PFR boundary (iy = 0, ix = 1..ixpt1 and
          ixpt2+1..nx, through the cut), outer target (bottom -> top)
  wall 3  PF wall: vessel wall points 181..193 (as the PFR polygon of 2_uedge_vacuum),
          plus graded points on the straight joins to the strike points (see make_walls)

Writes input/walls_vnm_pfr.txt, input/dg.in, input/db.in (one D puff per boundary
face: 54 outer-boundary faces, then 24 PFR faces), input/opscript (exit current per
group -> tallies/exit_group_<g>, plus the neutral density of all groups and of a few
single groups, --density-groups) and input/segments.txt (group -> region, face, segment).
"""
import argparse
import sys
from pathlib import Path

import numpy as np

CASE = Path(__file__).resolve().parent.parent
UEDGE = CASE.parent / 'uedgeInfo'      # common UEDGE files (uedata.u, vesselwall, ...)
sys.path.insert(0, str(CASE.parent / 'pylib'))
import degas2py as d2  # noqa: E402

NVESSEL = 175          # vessel points 0..174 in wall 1 (as 3_vnm)
PFWALL = (181, 193)    # vessel points of the PF wall (as 2_uedge_vacuum)
EXIT_STRATUM = 3


def uedge_geometry():
    """Node chains of the UEDGE domain boundary (arrays of R, Z)."""
    lines = (UEDGE / 'uedata.u').read_text().split('\n')
    ixpt1, ixpt2 = int(lines[3].split()[1]), int(lines[3].split()[3])
    nx, ny, rm, zm = d2.read_uedge_mesh(UEDGE / 'uedata.u')
    P = lambda ix, iy, k: (rm[ix, iy, k], zm[ix, iy, k])            # noqa: E731
    north = [P(ix, ny - 1, 3) for ix in range(nx)] + [P(nx - 1, ny - 1, 4)]
    inner = [P(0, iy, 1) for iy in range(ny - 1, -1, -1)]            # top -> bottom (no N0)
    pfr_cells = list(range(ixpt1)) + list(range(ixpt2, nx))          # 0-based cell index
    pfr = [P(ix, 0, 1) for ix in range(ixpt1)] + [P(ixpt1 - 1, 0, 2)] \
        + [P(ix, 0, 1) for ix in range(ixpt2 + 1, nx)] + [P(nx - 1, 0, 2)]
    assert np.allclose(P(ixpt1 - 1, 0, 2), P(ixpt2, 0, 1)), 'PFR cut points differ'
    outer = [P(nx - 1, iy, 2) for iy in range(1, ny)]                # bottom -> top (no S, N)
    return dict(nx=nx, ixpt1=ixpt1, ixpt2=ixpt2, north=np.array(north),
                inner=np.array(inner), pfr=np.array(pfr), outer=np.array(outer),
                pfr_cells=pfr_cells)


def graded(a, b, h0, ratio=1.3):
    """Points strictly between a and b on the straight segment a-b, first spacing h0 at
    a, each next spacing `ratio` times larger (capped so the last one is not tiny)."""
    L = np.hypot(*(b - a))
    t, h, out = 0.0, h0, []
    while t + h + 0.5 * h * ratio < L:
        t += h
        out.append(a + (b - a) * t / L)
        h *= ratio
    return np.array(out).reshape(-1, 2)


def corner_relief(V, u, w, h=1e-4, extra=30.0):
    """Extra wall point that opens the vacuum corner at a source-face end to 90+extra deg.

    V: corner (end of a source face), u: direction from V along the source face,
    w: direction from V along the adjoining wall. DEGAS2 starts a surface-source flight
    10 nm (geom_epsilon) along the face normal from a random point on the face and does
    not check the zone (the check is disabled in sources.web for speed). If the vacuum
    corner at the face end is sharper than 90 deg, a start point within ~10 nm of the
    corner can lie in the solid on the other side, and that flight never ends. The
    point returned lies h from V, (90 + extra) deg from the face, on the wall side."""
    u = u / np.hypot(*u)
    n = np.array([-u[1], u[0]])
    if np.dot(n, w) < 0:          # normal pointing into the corner (towards the wall side)
        n = -n
    a = np.radians(extra)
    return V + h * (np.cos(a) * n - np.sin(a) * u)


def make_walls(g):
    vessel = np.column_stack(d2.read_wall(UEDGE / 'vesselwall'))
    w1 = np.vstack([vessel[:NVESSEL], g['north'][::-1], vessel[:1]])
    # wall 2: inner target (top->bottom, ends at S0), PFR chain (S0 .. S_nx), outer target
    w2 = np.vstack([g['inner'][:-1], g['pfr'], g['outer']])
    # PF wall. The segments joining it to the strike points (outer: S_nx -> point 181,
    # inner: point 193 -> S0) are ~2 cm long while the adjacent PFR faces are ~1-8 mm.
    # Triangle is not allowed to add boundary points (definegeometry2d calls it with
    # "Y"), so it fans thin triangles (2-4 degrees) from the far end of such a segment,
    # and rare flights then loop forever in particle_track. Graded points on those two
    # segments (same straight lines, so the geometry is unchanged) avoid the slivers.
    # The corners at the strike points (37.6 and 63.6 deg) are opened to 120 deg by one
    # extra point 0.1 mm away (corner_relief), cutting a tiny notch out of the solid.
    pf = vessel[PFWALL[0]:PFWALL[1] + 1]
    S0, Snx = g['pfr'][0], g['pfr'][-1]
    Qo = corner_relief(Snx, g['pfr'][-2] - Snx, pf[0] - Snx)
    Qi = corner_relief(S0, g['pfr'][1] - S0, pf[-1] - S0)
    h0 = np.hypot(*(Qo - Snx))                 # start the grading at the notch size
    w3 = np.vstack([Qo, graded(Qo, pf[0], h0), pf, graded(Qi, pf[-1], h0)[::-1], Qi])
    # wallfile format: number of walls; the point counts; then all points, wall by wall
    with open(CASE / 'input/walls_vnm_pfr.txt', 'w') as f:
        f.write(f'3\n{len(w1)} {len(w2)} {len(w3)}\n')
        for k, w in enumerate((w1, w2, w3), 1):
            f.write(f'# wall {k}\n' + ''.join(f'{r} {z}\n' for r, z in w))
    k0 = len(g['inner']) - 1                 # index of S0 (inner target bottom) in wall 2
    k1 = k0 + len(g['pfr']) - 1              # index of S_nx (outer target bottom)
    return len(w1), len(w2), len(w3), k0, k1


DGIN = """symmetry cylindrical
wallfile ./input/walls_vnm_pfr.txt
bounds 0.75 2.5  0.0 3.1
end_prep
# ---- SOL vacuum + vessel wall: identical to 3_vnm ----
new_zone plasma
new_polygon
   stratum 1
   wall 1 0 {n1m2}
   print_polygon poly_1
   triangulate_to_zones
new_zone solid
new_polygon
   stratum 2
   material C
   recyc_coef 1.0
   outer 0 1 2 3
   wall 1 0 {nv} reverse
   wall 1 {n1m2}
   print_polygon poly_2
   triangulate_polygon
# ---- UEDGE domain = exit: outer boundary, inner target, PFR boundary, outer target ----
new_zone exit
new_polygon
   stratum 3
   wall 1 {nv} {n1m2}
   wall 2 0 {n2m1}
   print_polygon poly_3
   triangulate_to_zones
# ---- PFR vacuum: PFR boundary + PF wall ----
new_zone plasma
new_polygon
   stratum 4
   wall 2 {k0} {k1}
   wall 3 0 {n3m1}
   print_polygon poly_4
   triangulate_to_zones
# ---- solid below the targets and PF wall ----
new_zone solid
new_polygon
   stratum 5
   material C
   recyc_coef 1.0
   outer 3 0
   wall 1 {n1m2}
   wall 2 0 {k0}
   wall 3 0 {n3m1} reverse
   wall 2 {k1} {n2m1}
   wall 1 {nv}
   print_polygon poly_5
   triangulate_polygon
polygon_nc_file ./output/polygons.nc
end
"""


def make_dgin(n1, n2, n3, k0, k1):
    (CASE / 'input/dg.in').write_text(DGIN.format(n1m2=n1 - 2, nv=NVESSEL, n2m1=n2 - 1,
                                                  n3m1=n3 - 1, k0=k0, k1=k1))


def face_segments(g, n2):
    """Exit-polygon segment number of each source face, from the polygon side order:
    the exit polygon lists wall 1 points NVESSEL..n1-2 (outer boundary, from the outer
    target end to the inner one), then wall 2. The side joining listed points s and s+1
    (0-based) gets segment number s+1 (checked against polygons.nc by
    scripts/check_segments.py; run it after any change of the geometry)."""
    nb = len(g['north']) - 1                       # 54 outer-boundary faces
    ninner = len(g['inner']) - 1                   # wall-2 points before S0
    # outer boundary: listed reversed (face of cell ix = nb-1-s), segments 0..nb-1
    sol = [(ix, nb - ix) for ix in range(nb)]                 # (cell ix, segment)
    first_pfr = nb + 1 + ninner + 1                # segment of the side S0 -> next PFR node
    pfr = [(ix, first_pfr + j) for j, ix in enumerate(g['pfr_cells'])]
    return sol, pfr


def make_dbin_opscript(groups, nflights, strength, density_groups):
    with open(CASE / 'input/db.in', 'w') as f:
        f.write('plasma_file ./input/rb.in\n\n')
        for region, ix, seg in groups:
            f.write(f'# {region} face of UEDGE cell ix={ix + 1}\n'
                    'new_source_group\n  source_type puff\n  source_geom surface\n'
                    '  source_species D\n  source_root_sp D\n'
                    f'  source_nflights {nflights}\n  specify_current\n'
                    f'  source_stratum {EXIT_STRATUM}\n  source_segment {seg}\n'
                    f'  source_strength {strength:g}\nend_source_group\n\n')
    with open(CASE / 'input/opscript', 'w') as f:
        for gnum in range(1, len(groups) + 1):
            f.write('  Tally           9\n'
                    f'  Group           {gnum}\n'
                    '  Rank 1 :      * +\n  Rank 2 :      * +\n  Order         1 2\n'
                    '  Dimension       1\n'
                    f'  File  tallies/exit_group_{gnum}\n'
                    ' --------------------------------------------------------\n')
        f.write(d2.vnm.density_opscript(density_groups))
    with open(CASE / 'input/segments.txt', 'w') as f:
        f.write('# group  region  uedge_ix  exit_segment\n')
        for gnum, (region, ix, seg) in enumerate(groups, 1):
            f.write(f'{gnum:4d}  {region:5s}  {ix + 1:3d}  {seg:4d}\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--nflights', type=int, default=500000)
    p.add_argument('--strength', type=float, default=1e20)
    p.add_argument('--density-groups', type=int, nargs='*', default=None,
                   help='groups whose density map is written; default: outer-boundary '
                   'faces next to the targets, top, outer midplane + two PFR faces')
    a = p.parse_args()
    g = uedge_geometry()
    n1, n2, n3, k0, k1 = make_walls(g)
    make_dgin(n1, n2, n3, k0, k1)
    sol, pfr = face_segments(g, n2)
    groups = [('sol', ix, s) for ix, s in sol] + [('pfr', ix, s) for ix, s in pfr]
    if a.density_groups is None:            # outer wall: group = ix; PFR: one face per leg
        bR, bZ = d2.uedge_outer_boundary(*d2.read_uedge_mesh(UEDGE / 'uedata.u')[2:])
        pfr_ix = [ix + 1 for _, ix, _ in groups[len(sol):]]
        dens = d2.vnm.showcase_faces(bR, bZ) + [
            len(sol) + 1 + pfr_ix.index(ix) for ix in (pfr_ix[len(pfr_ix) // 4],
                                                       pfr_ix[3 * len(pfr_ix) // 4])]
    else:
        dens = a.density_groups
    make_dbin_opscript(groups, a.nflights, a.strength, dens)
    print(f'walls {n1}/{n2}/{n3} points; {len(sol)} outer-boundary + {len(pfr)} PFR faces; '
          f'{a.nflights} flights/group; density maps for groups {dens}')
