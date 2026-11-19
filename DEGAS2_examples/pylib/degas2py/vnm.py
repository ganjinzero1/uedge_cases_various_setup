"""Vacuum neutral model (VNM): tele-transport matrices from the exit tallies.

Replaces plot_transportmatrix*.py / read_tally_exitcurrent.py (matrix part).

Each source group g (one per UEDGE-boundary segment) launches D atoms from one
segment; outputbrowser writes the exit current per exit segment and species to
tallies/exit_group_<g>. The matrices are normalised by the source strength:

    Mat_D0[i, j]   D atoms launched from segment i that return as D atoms through j
    Mat_D2[i, j]   ... that return as D2 molecules (molecules per launched atom)
    Mat_Dtot       = Mat_D0 + 2 * Mat_D2  (atoms, rows sum to 1 for a fully recycling wall)

Rows = source segment, columns = receiving segment, both in boundary-segment order
(segment number - first_segment). For Donly (atoms re-emitted as atoms) Mat_D2 = 0.
"""
from pathlib import Path

import numpy as np

from .tally import read_tally


def source_strengths(dbin):
    """source_strength of every source group in a db.in, in group order."""
    return np.array([float(l.split()[1]) for l in Path(dbin).read_text().split('\n')
                     if l.strip().startswith('source_strength')])


def block_matrices(tally_dir, strengths, groups, segments, species=('D', 'D2')):
    """Matrices for source groups `groups` (rows, 1-based group numbers) and receiving
    exit segments `segments` (columns). Exit current through segments not listed is
    ignored here (see exit_totals). Returns {'Mat_D0', 'Mat_D2', 'Mat_Dtot'}."""
    col = {s: j for j, s in enumerate(segments)}
    M = {sp: np.zeros((len(groups), len(segments))) for sp in species}
    for i, g in enumerate(groups):
        t = read_tally(Path(tally_dir) / f'exit_group_{g}')
        seg_of = dict(zip(t.sectors['diagnostic'].astype(int),       # diagnostic row ->
                          t.sectors['segment'].astype(int)))          # exit segment
        for sp in species:
            rows, v = t.by_species(sp)
            for r, x in zip(rows, v):
                j = col.get(seg_of[r])
                if j is not None:
                    M[sp][i, j] = x / strengths[g - 1]
    out = {'Mat_D0': M['D'], 'Mat_D2': M['D2']}
    out['Mat_Dtot'] = out['Mat_D0'] + 2 * out['Mat_D2']
    return out


def exit_matrices(tally_dir, strengths, first_segment=2, species=('D', 'D2')):
    """{'Mat_D0', 'Mat_D2', 'Mat_Dtot'} from tally_dir/exit_group_<g>, g = 1..n, with
    group g launched from segment first_segment + g - 1 (the layout of 3_vnm)."""
    n = len(strengths)
    return block_matrices(tally_dir, strengths, range(1, n + 1),
                          range(first_segment, first_segment + n), species)


def exit_totals(tally_dir, strengths, groups, species=('D', 'D2')):
    """Total exit current (all exit segments) per group, normalised: D + 2 D2 atoms.
    With a fully recycling wall this is 1 for every group."""
    tot = []
    for g in groups:
        t = read_tally(Path(tally_dir) / f'exit_group_{g}')
        s = sum(t.by_species(sp)[1].sum() * (2 if sp == 'D2' else 1) for sp in species)
        tot.append(s / strengths[g - 1])
    return np.array(tot)


DESCRIPTIONS = {
    'Mat': 'Tele-transport matrix for D atoms (= Mat_D0; kept for UEDGE VNM input)',
    'Mat_D0': 'D atoms returning as D atoms, per launched D atom',
    'Mat_D2': 'D atoms returning as D2 molecules, molecules per launched D atom',
    'Mat_Dtot': 'Mat_D0 + 2*Mat_D2: returning D atoms incl. those in D2',
}


def write_h5(fname, mats):
    """Write the matrices (plus 'Mat' = Mat_D0, the dataset name UEDGE reads)."""
    import h5py
    with h5py.File(fname, 'w') as f:
        for k, v in {'Mat': mats['Mat_D0'], **mats}.items():
            d = f.create_dataset(k, data=v)
            d.attrs['description'] = (f'{DESCRIPTIONS[k]} ({v.shape[0]}x{v.shape[1]}); '
                                      'row = source segment, column = receiving segment')


def read_h5(fname):
    """All datasets of a matrix file. Old single-matrix files (only 'Mat' = D -> D, e.g.
    3_vnm/reference) get Mat_D0 = Mat, Mat_D2 = 0, Mat_Dtot = Mat (exact when no D2 is
    re-emitted, as in the VNM cases with hdesorbc_atom)."""
    import h5py
    with h5py.File(fname) as f:
        M = {k: f[k][:] for k in f}
    if 'Mat' in M and 'Mat_D0' not in M:
        M['Mat_D0'] = M['Mat']
        M['Mat_D2'] = np.zeros_like(M['Mat'])
        M['Mat_Dtot'] = M['Mat']
    return M


# --------------------------------------------------------------------------- density output
DENSITY_TALLY = 11        # 'neutral density' in the VNM geometries (no diagnostic surfaces)


def showcase_faces(R, Z):
    """UEDGE cells ix (1-based) of four outer-boundary faces to show single-source densities
    for: next to the inner target, top (max Z), outer midplane (max R), next to the outer
    target. R, Z = the nx+1 nodes of the outer boundary (uedge_outer_boundary)."""
    Rm, Zm = 0.5 * (R[1:] + R[:-1]), 0.5 * (Z[1:] + Z[:-1])
    n = len(Rm)
    return sorted({2, int(np.argmax(Zm)) + 1, int(np.argmax(Rm)) + 1, n - 1})


def density_opscript(groups, tally=DENSITY_TALLY):
    """outputbrowser blocks for the neutral density tally: all groups together
    (tallies/neutral_density) and each group g of `groups` (tallies/density_group_<g>)."""
    out = ''
    for g, name in [(0, 'neutral_density')] + [(g, f'density_group_{g}') for g in groups]:
        out += (f'  Tally          {tally}\n'
                f'  Group           {g}\n'
                '  Rank 1 :      * +\n  Rank 2 :      * +\n  Order         1 2\n'
                f'  File  tallies/{name}\n'
                ' --------------------------------------------------------\n')
    return out
