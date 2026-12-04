"""Make the standard set of figures of one case, or of all cases that have been run.

    python plotting/plot_case.py <case> [<case> ...] [--format png,pdf] [--dpi 200]
                                 [--outdir DIR]
    python plotting/plot_case.py all

Figures go to <case>/figures/ (or DIR/<case>/ with --outdir):

  every case          geometry            UEDGE mesh, dg.in polygons, DEGAS2 cells
  1, 2, 5a, 5b        density_D, density_D2   neutral densities (plot_density.py)
  5a, 5b              wall_sources        UEDGE boundary flux -> wall segments
                                          (plot_wall_sources.py)
  1, 5a, 5b           compare_<other>_D, _D2  density of two cases and their ratio
                      (plot_compare.py; when both cases have been run):
                        1:  2_uedge_vacuum              (vacuum region)
                        5a: 1_uedge_novacuum            (wall recycling, no vacuum)
                        5b: 2_uedge_vacuum              (wall recycling, with vacuum)
                            5a_uedge_novacuum_wallrecyc (vacuum region, with wall recycling)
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
CASES = ['1_uedge_novacuum', '2_uedge_vacuum', '3_vnm', '4_vnm_pfr',
         '5a_uedge_novacuum_wallrecyc', '5b_uedge_vacuum_wallrecyc']
# comparison figures of a case: (case A, case B) -> ratio B / A
COMPARE = {
    '1_uedge_novacuum': [('1_uedge_novacuum', '2_uedge_vacuum')],
    '5a_uedge_novacuum_wallrecyc': [('1_uedge_novacuum', '5a_uedge_novacuum_wallrecyc')],
    '5b_uedge_vacuum_wallrecyc': [('2_uedge_vacuum', '5b_uedge_vacuum_wallrecyc'),
                                  ('5a_uedge_novacuum_wallrecyc', '5b_uedge_vacuum_wallrecyc')],
}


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
        outdir = Path(a.outdir).resolve() / case.name if a.outdir else case / 'figures'
        opts = ['--format', a.format, '--dpi', a.dpi]
        if a.outdir:
            opts += ['--outdir', outdir]
        ok &= run('plot_geometry.py', case, *opts)
        if (case / 'scripts/exit_matrix.py').exists():          # VNM case
            ok &= run('plot_vnm_density.py', case, *opts)
            ok &= run('plot_vnm_matrix.py', case, *opts)
        else:
            ok &= run('plot_density.py', case, *opts)
            if (case / 'input/wall_source_map.txt').exists():
                ok &= run('plot_wall_sources.py', case, *opts)
            for A, B in COMPARE.get(case.name, []):
                A, B = case.parent / A, case.parent / B
                other = A if B == case else B
                if (A / 'output').is_dir() and (B / 'output').is_dir():
                    ok &= run('plot_compare.py', A, B, '--format', a.format, '--dpi', a.dpi,
                              '--outdir', outdir, '--name', f'compare_{other.name}')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
