"""Generate the VNM-specific DEGAS2 inputs for 3_vnm.

    python scripts/make_vnm_inputs.py [--nflights N] [--strength S]

Writes (paths relative to the case directory):
  input/wall_+UEDGEboundary.txt      vessel wall (first NVESSEL points of
                                     ../uedgeInfo/vesselwall) + UEDGE outer
                                     (north) boundary, reversed, closed
  input/db.in                        one surface 'puff' source of D atoms per
                                     UEDGE-boundary segment (stratum 3)
  input/opscript                     outputbrowser script: exit current
                                     (tally 9) per source group -> tallies/,
                                     plus the neutral density of all groups and of
                                     a few single groups (--density-groups)
  input/segments.txt                 group -> UEDGE cell ix of the source face
"""
import argparse
import sys
from pathlib import Path
import numpy as np

CASE = Path(__file__).resolve().parent.parent
UEDGE = CASE.parent / 'uedgeInfo'      # common UEDGE files (uedata.u, vesselwall, ...)
sys.path.insert(0, str(CASE.parent / 'pylib'))
from degas2py import vnm  # noqa: E402

NVESSEL = 175          # vessel points kept: index 0..174 (see dg.in: wall 1 0 175 ...)
FIRST_SEG = 2          # first segment of the exit stratum that faces the plasma


def read_wall(fname):
    lines = Path(fname).read_text().split('\n')
    n = int(lines[1])
    return np.array([[float(x) for x in lines[i + 2].split()[:2]] for i in range(n)])


def make_wall():
    wall = read_wall(UEDGE / 'vesselwall')
    R = np.loadtxt(UEDGE / 'uedge_northbound_R')
    Z = np.loadtxt(UEDGE / 'uedge_northbound_Z')
    Rn = np.append(np.concatenate((wall[:NVESSEL, 0], R[::-1])), wall[0, 0])
    Zn = np.append(np.concatenate((wall[:NVESSEL, 1], Z[::-1])), wall[0, 1])
    with open(CASE / 'input/wall_+UEDGEboundary.txt', 'w') as f:
        f.write('1\n' + str(len(Rn)) + '\n')
        for r, z in zip(Rn, Zn):
            f.write(f'{r} {z}\n')
    return R, Z            # nodes of the UEDGE outer boundary (nseg = len(R) - 1)


def make_dbin(nseg, nflights, strength):
    with open(CASE / 'input/db.in', 'w') as f:
        f.write('plasma_file ./input/rb.in\n\n')
        for seg in range(FIRST_SEG, FIRST_SEG + nseg):
            f.write('new_source_group\n'
                    '  source_type puff\n'
                    '  source_geom surface\n'
                    '  source_species D\n'
                    '  source_root_sp D\n'
                    f'  source_nflights {nflights}\n'
                    '  specify_current\n'
                    '  source_stratum 3\n'
                    f'  source_segment {seg}\n'
                    f'  source_strength {strength:g}\n'
                    'end_source_group\n\n')


def make_opscript(nseg, density_groups):
    with open(CASE / 'input/opscript', 'w') as f:
        for g in range(1, nseg + 1):
            f.write('  Tally           9\n'
                    f'  Group           {g}\n'
                    '  Rank 1 :      * +\n'
                    '  Rank 2 :      * +\n'
                    '  Order         1 2\n'
                    '  Dimension       1\n'
                    f'  File  tallies/exit_group_{g}\n'
                    ' --------------------------------------------------------\n')
        f.write(vnm.density_opscript(density_groups))
    with open(CASE / 'input/segments.txt', 'w') as f:
        f.write('# group  region  uedge_ix  exit_segment\n')
        for g in range(1, nseg + 1):        # group g = face of UEDGE cell ix = g
            f.write(f'{g:4d}  {"sol":5s}  {g:3d}  {FIRST_SEG + g - 1:4d}\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--nflights', type=int, default=500000,
                   help='flights per source group (reference: 500000)')
    p.add_argument('--strength', type=float, default=1e20,
                   help='source strength per group [particles/s]')
    p.add_argument('--density-groups', type=int, nargs='*', default=None,
                   help='groups (= UEDGE ix of the source face) whose density map is '
                   'written; default: faces next to the targets, top, outer midplane')
    a = p.parse_args()
    R, Z = make_wall()
    nseg = len(R) - 1
    dens = vnm.showcase_faces(R, Z) if a.density_groups is None else a.density_groups
    make_dbin(nseg, a.nflights, a.strength)
    make_opscript(nseg, dens)
    print(f'{nseg} boundary segments; {a.nflights} flights/group; density maps for groups '
          f'{dens}; files written in {CASE}')
