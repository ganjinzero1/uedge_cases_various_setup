"""Shared setup for the plotting scripts: finds degas2py and a case's files."""
import argparse
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / 'pylib'))


def parser(doc):
    p = argparse.ArgumentParser(description=doc,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('case', help='case directory, e.g. 2_uedge_vacuum')
    p.add_argument('--show', action='store_true', help='open the figures in a window')
    p.add_argument('--format', default='png', help='png (default), pdf, eps, ... '
                   '(comma separated for several)')
    p.add_argument('--outdir', default=None, help='where to write figures '
                   '(default <case>/figures)')
    p.add_argument('--dpi', type=float, default=200, help='resolution of raster figures')
    return p


def setup(args):
    import matplotlib
    if not args.show:
        matplotlib.use('Agg')
    case = Path(args.case).resolve()
    if not (case / 'output').is_dir():
        sys.exit(f'{case}: no output/ directory, run the case first (tools/run_degas2.sh)')
    return case


def dg_keyword(case, key):
    """Value of a keyword in the case's dg.in (e.g. wallfile), path relative to the case."""
    for line in (case / 'input/dg.in').read_text().split('\n'):
        t = line.split('#')[0].split()
        if len(t) >= 2 and t[0] == key:
            return case / t[1]
    return None


def save(fig, case, name, args):
    out = Path(args.outdir).resolve() if args.outdir else case / 'figures'
    out.mkdir(parents=True, exist_ok=True)
    for fmt in args.format.split(','):
        f = out / f'{name}.{fmt}'
        fig.savefig(f, bbox_inches='tight', pad_inches=0.03, dpi=getattr(args, 'dpi', 200))
        print('wrote', f)


def tally_dir(case):
    """Folder with the outputbrowser files: <case>/tallies, or the case folder itself
    (older runs wrote them there)."""
    return case / 'tallies' if (case / 'tallies').is_dir() else case


def find_tally(case, name):
    """Tally file whose title (first line) is 'name', or None. Looks at the title, not
    the file name: file names in an outputbrowser script can be wrong when tally
    numbers shifted (e.g. after adding a diagnostic in dg.in)."""
    for f in sorted(tally_dir(case).iterdir()):
        if f.is_file() and f.stat().st_size < 50e6 and not f.suffix:
            try:
                with open(f) as fh:
                    head = fh.read(200)
            except (UnicodeDecodeError, OSError):
                continue
            first = next((l.strip() for l in head.split('\n') if l.strip()), '')
            if first.strip("':") == name:
                return f
    return None


def poly_files(case):
    """poly_* outlines written by definegeometry2d (print_polygon), sorted by name."""
    return sorted(p for p in case.glob('poly_*') if re.match(r'poly_\w+$', p.name))
