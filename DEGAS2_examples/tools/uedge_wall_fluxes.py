"""Write the UEDGE ion fluxes through the outer and PFR boundaries to a text table.

    python tools/uedge_wall_fluxes.py <uedge_case_dir> [--input input.yaml]
                                      [--out uedgeInfo/uedge_wall_fluxes.txt]

Needs UEDGE + uetools (run it once; the table is kept in uedgeInfo/ next to uedata.u,
so the cases that use it run without UEDGE). The UEDGE case is restored with
uetools.Case(<input>) and evaluated once without iterating (ftol = 1e20), then for the
first ion species (D+) it writes one line per boundary face:

  region  outer = UEDGE outer ("north") boundary, iy = ny face of cell (ix, ny)
          pfr   = private-flux boundary, iy = 0 face of cell (ix, 1), ix outside the core
  ix      UEDGE cell index (1..nx)
  R1 Z1 R2 Z2   face end points (m): nodes ix-1 and ix of the boundary, as in uedata.u
  fniy    UEDGE fniy through the face (1/s), UEDGE sign (+ = increasing iy)
  to_wall ion current towards the wall (1/s): max(fniy, 0) outer, max(-fniy, 0) PFR
  te ti   electron / ion temperature (eV) of the boundary cell (iy = ny or iy = 1)
  ni      ion density (m^-3) of the boundary cell
  cs      sound speed sqrt((te + ti) e / m_i) (m/s), used as the ion impact velocity
          in the DEGAS2 sheath model

tools/make_wall_sources.py turns this table into DEGAS2 plate sources.

The uedgeInfo/uedata.u of the examples comes from
  ~/degas2_github_serial_forUEDGE/degas2/runs/LDRD_standard_Case/nomol_tg_lores
(input.yaml + nomol.hdf5; bbb.writemcnfile of that state reproduces uedata.u).
"""
import argparse
import datetime
import os
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('uedge_case', help='UEDGE case directory (input file + save file)')
    p.add_argument('--input', default='input.yaml', help='uetools input file in that directory')
    p.add_argument('--out', default=str(Path(__file__).resolve().parent.parent
                                        / 'uedgeInfo/uedge_wall_fluxes.txt'))
    a = p.parse_args()
    out = Path(a.out).resolve()
    case = Path(a.uedge_case).resolve()

    import numpy as np
    os.chdir(case)                      # uetools reads the save/grid files from here
    from uetools import Case
    import uedge
    from uedge import bbb, com
    Case(a.input)
    bbb.ftol = 1e20                     # evaluate the restored state, do not iterate
    bbb.issfon = 0
    bbb.exmain()

    nx, ny = int(com.nx), int(com.ny)
    ixpt1, ixpt2 = int(com.ixpt1[0]), int(com.ixpt2[0])
    rm, zm = com.rm, com.zm
    fniy = bbb.fniy[:, :, 0]
    te, ti, ni = bbb.te / bbb.ev, bbb.ti / bbb.ev, bbb.ni[:, :, 0]
    mi = bbb.mi[0]

    rows = []
    for ix in range(1, nx + 1):         # outer boundary: north face of cell (ix, ny)
        f = fniy[ix, ny]
        rows.append(('outer', ix, rm[ix, ny, 3], zm[ix, ny, 3], rm[ix, ny, 4], zm[ix, ny, 4],
                     f, max(f, 0.0), te[ix, ny], ti[ix, ny], ni[ix, ny]))
    for ix in list(range(1, ixpt1 + 1)) + list(range(ixpt2 + 1, nx + 1)):  # PFR: south face of (ix, 1)
        f = fniy[ix, 0]
        rows.append(('pfr', ix, rm[ix, 1, 1], zm[ix, 1, 1], rm[ix, 1, 2], zm[ix, 1, 2],
                     f, max(-f, 0.0), te[ix, 1], ti[ix, 1], ni[ix, 1]))

    shown = ('~/' + str(case.relative_to(Path.home()))) if case.is_relative_to(Path.home()) else case
    tot = {r: sum(x[7] for x in rows if x[0] == r) for r in ('outer', 'pfr')}
    core = fniy[ixpt1 + 1:ixpt2 + 1, 0].sum()
    hdr = [
        'UEDGE D+ fluxes through the outer and PFR boundaries (tools/uedge_wall_fluxes.py)',
        f'UEDGE case: {shown} ({a.input})',
        f'UEDGE {getattr(uedge, "__version__", "?")}, written {datetime.date.today()}',
        f'nx ny ixpt1 ixpt2 = {nx} {ny} {ixpt1} {ixpt2}',
        f'total to_wall: outer {tot["outer"]:.4e} 1/s, pfr {tot["pfr"]:.4e} 1/s; '
        f'(core boundary fniy {core:.3e} 1/s, not used)',
        f'for reference, target fluxes: inner {-bbb.fnix[0, 1:ny + 1, 0].sum():.4e}, '
        f'outer {bbb.fnix[nx, 1:ny + 1, 0].sum():.4e} 1/s',
        'region ix R1 Z1 R2 Z2 (m) fniy to_wall (1/s) te ti (eV) ni (m^-3) cs (m/s)',
    ]
    lines = ['# ' + h for h in hdr]
    for r in rows:
        cs = np.sqrt((r[8] + r[9]) * bbb.ev / mi)
        lines.append(f'{r[0]:5s} {r[1]:3d} ' + ' '.join(f'{v: .8e}' for v in r[2:]) +
                     f' {cs: .6e}')
    out.write_text('\n'.join(lines) + '\n')
    print(f'wrote {out}')
    print(f'  outer {tot["outer"]:.4e} 1/s, pfr {tot["pfr"]:.4e} 1/s')


if __name__ == '__main__':
    main()
