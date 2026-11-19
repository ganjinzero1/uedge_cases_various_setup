"""Make the standard set of figures of one case, or of all cases that have been run.

    python plotting/plot_case.py <case> [<case> ...] [--format png,pdf] [--dpi 200]
                                 [--outdir DIR]
    python plotting/plot_case.py all

Figures go to <case>/figures/ (or DIR/<case>/ with --outdir):

  every case          geometry            UEDGE mesh, dg.in polygons, DEGAS2 cells
  1_uedge_novacuum,   density_D, density_D2   neutral densities (plot_density.py)
  2_uedge_vacuum
  1_uedge_novacuum    compare_2_uedge_vacuum_D, _D2   with vs without vacuum region
                      (plot_compare.py; when both cases have been run)
  3_vnm, 4_vnm_pfr    vnm_density_D       vacuum density, all faces emitting
                      vnm_density_faces   vacuum density from single faces
                      vnm_matrix, vnm_rowsums, vnm_colsums   tele-transport matrix
                      (4_vnm_pfr also *_pf for the private-flux region)

Each figure comes from one of the scripts named above, which can also be run on their
own (see their --help for more options).
"""
import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
CASES = ['1_uedge_novacuum', '2_uedge_vacuum', '3_vnm', '4_vnm_pfr']


def run(script, *args):
    cmd = [sys.executable, str(HERE / script), *map(str, args)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    for l in r.stdout.splitlines():
        if l.startswith('wrote'):
            print('  ' + l.replace(str(REPO) + '/', ''))
    if r.returncode:
        print(f'  {script} failed:\n' + r.stderr[-2000:])
    return r.returncode == 0


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('cases', nargs='+', help="case directories, or 'all'")
    p.add_argument('--format', default='png')
    p.add_argument('--dpi', default='200')
    p.add_argument('--outdir', default=None, help='write to DIR/<case>/ instead of <case>/figures/')
    a = p.parse_args()
    cases = [REPO / c for c in CASES] if a.cases == ['all'] else [Path(c).resolve() for c in a.cases]
    ok = True
    for case in cases:
        if not (case / 'output').is_dir():
            print(f'{case.name}: not run yet, skipped')
            continue
        print(case.name)
        opts = ['--format', a.format, '--dpi', a.dpi]
        if a.outdir:
            opts += ['--outdir', Path(a.outdir).resolve() / case.name]
        ok &= run('plot_geometry.py', case, *opts)
        if (case / 'scripts/exit_matrix.py').exists():          # VNM case
            ok &= run('plot_vnm_density.py', case, *opts)
            ok &= run('plot_vnm_matrix.py', case, *opts)
        else:
            ok &= run('plot_density.py', case, *opts)
            other = case.parent / '2_uedge_vacuum'
            if case.name == '1_uedge_novacuum' and (other / 'output').is_dir():
                ok &= run('plot_compare.py', case, other, *opts)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
