"""VNM tele-transport matrices: matrix maps, row sums and column sums.

    python plotting/plot_vnm_matrix.py <case> [--h5 FILE] [--write-h5 FILE]
                                       [--show] [--format png] [--outdir DIR]

Matrices (Mat_D0, Mat_D2, Mat_Dtot; see pylib/degas2py/vnm.py) are read from --h5
(default <case>/output/transport_matrix.h5, as written by scripts/exit_matrix.py).
If that file does not exist they are built from the exit_group_<g> tally files
(<case>/tallies or <case>) and the source strengths in <case>/input/db.in;
--write-h5 FILE saves them (datasets Mat = Mat_D0, Mat_D0, Mat_D2, Mat_Dtot).

Writes vnm_matrix (D->D, and D->D2 if present), vnm_rowsums (per source segment:
returned as D, as D in D2, total = 1 for a fully recycling wall), vnm_colsums; for
4_vnm_pfr also vnm_matrix_pf, vnm_rowsums_pf, vnm_colsums_pf (PFR, datasets Mat_pf_*).
Replaces plot_transportmatrix.py, plot_transportmatrix_PET*.py,
plot_transportmatrix_directfrom_degas2output.py.
"""
from _common import parser, setup, save, tally_dir

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import colors
import degas2py as d2


def load(case, args):
    if args.h5:                       # as given (relative to cwd), else relative to the case
        h5 = Path(args.h5) if Path(args.h5).exists() else case / args.h5
        if not h5.exists():
            raise SystemExit(f'--h5 {args.h5}: file not found')
    else:
        h5 = case / 'output/transport_matrix.h5'
    if h5.exists() and not args.write_h5:
        print('matrices from', h5)
        return d2.vnm.read_h5(h5)
    tdir = tally_dir(case)
    print('matrices from', tdir / 'exit_group_*', 'and', case / 'input/db.in')
    M = d2.vnm.exit_matrices(tdir, d2.vnm.source_strengths(case / 'input/db.in'))
    if args.write_h5:
        d2.vnm.write_h5(args.write_h5, M)
        print('wrote', args.write_h5)
    return M


def plot_region(M, prefix, label, case, args):
    """Matrix map, row sums and column sums of one region (prefix 'Mat' or 'Mat_pf')."""
    tag = '' if prefix == 'Mat' else '_' + prefix.split('_', 1)[1]
    D0, D2, Dt = M[f'{prefix}_D0'], M[f'{prefix}_D2'], M[f'{prefix}_Dtot']
    show = [(D0, r'D $\rightarrow$ D')]
    if D2.any():
        show.append((D2, r'D $\rightarrow$ D$_2$ (molecules)'))
    pos = np.concatenate([m[m > 0] for m, _ in show])
    norm = colors.LogNorm(vmin=max(pos.min(), pos.max() * 1e-6), vmax=pos.max())

    fig, ax = plt.subplots(1, len(show), figsize=(4.2 * len(show), 3.3), squeeze=False)
    for a, (m, title) in zip(ax[0], show):
        im = a.imshow(np.where(m > 0, m, np.nan), origin='lower', cmap='jet', norm=norm)
        a.set_title(f'{label}: {title}')
        a.set_xlabel('receiving segment index')
    ax[0, 0].set_ylabel('source segment index')
    fig.colorbar(im, ax=ax[0].tolist(), shrink=0.9)
    save(fig, case, f'vnm_matrix{tag}', args)

    n = np.arange(D0.shape[0])
    for name, axis, xlabel in (('vnm_rowsums', 1, 'source segment index'),
                               ('vnm_colsums', 0, 'receiving segment index')):
        fig, a = plt.subplots(figsize=(4.5, 3))
        a.plot(n, D0.sum(axis), label='as D')
        if D2.any():
            a.plot(n, 2 * D2.sum(axis), label=r'as D in D$_2$')
        a.plot(n, Dt.sum(axis), 'k--', label='total')
        a.set_xlabel(xlabel)
        a.set_ylabel('fraction of launched D')
        a.set_title(f'{label}: ' + ('returned per source (should be 1)' if axis == 1
                                    else 'received, uniform source'))
        a.legend(fontsize=8)
        save(fig, case, f'{name}{tag}', args)


def main():
    p = parser(__doc__)
    p.add_argument('--h5', default=None)
    p.add_argument('--write-h5', default=None)
    args = p.parse_args()
    case = setup(args)
    M = load(case, args)
    plot_region(M, 'Mat', 'outer wall', case, args)
    if 'Mat_pf_D0' in M:                       # 4_vnm_pfr: also the private-flux region
        plot_region(M, 'Mat_pf', 'PFR', case, args)
    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
