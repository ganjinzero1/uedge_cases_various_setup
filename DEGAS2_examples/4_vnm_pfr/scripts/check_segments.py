"""Check that every source group of input/db.in launches from the intended UEDGE face.

    python scripts/check_segments.py        (after the geometry step: output/polygons.nc)

For each group in input/segments.txt the face midpoint (from uedata.u) must coincide
with the midpoint of an exit-polygon (stratum 3) triangle side that carries that
segment label in output/polygons.nc.
"""
import sys
from pathlib import Path

import numpy as np

CASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(CASE.parent / 'pylib'))
sys.path.insert(0, str(CASE / 'scripts'))
import degas2py as d2  # noqa: E402
from make_vnm_inputs import uedge_geometry, EXIT_STRATUM  # noqa: E402


def labelled_sides(cells, stratum):
    """{segment: [midpoint, ...]} of the labelled sides of the polygons of a stratum."""
    out = {}
    for c in cells:
        if c.stratum != stratum:
            continue
        P = c.outline
        for k in range(c.nPoints):
            s = int(c.segment[k])
            mid = (P[k] + P[(k + 1) % c.nPoints]) / 2
            out.setdefault(s, []).append(mid)
    return out


def main():
    g = uedge_geometry()
    cells = d2.read_polygons(CASE / 'output/polygons.nc')
    sides = labelled_sides(cells, EXIT_STRATUM)
    rows = [l.split() for l in (CASE / 'input/segments.txt').read_text().split('\n')
            if l.strip() and not l.startswith('#')]
    bad = 0
    for gnum, region, ix, seg in rows:
        ix, seg = int(ix) - 1, int(seg)
        if region == 'sol':
            a, b = g['north'][ix], g['north'][ix + 1]
        else:
            j = g['pfr_cells'].index(ix)
            a, b = g['pfr'][j], g['pfr'][j + 1]
        mid = (a + b) / 2
        d = min((np.hypot(*(m - mid)) for m in sides.get(seg, [])), default=np.inf)
        if d > 1e-6:
            bad += 1
            print(f'group {gnum} ({region} ix={ix + 1}): segment {seg} is not that face '
                  f'(distance {d:.3g} m)')
    print(f'{len(rows) - bad}/{len(rows)} source groups launch from the intended face')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
