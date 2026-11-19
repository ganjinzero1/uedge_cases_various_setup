"""Geometry of a case: UEDGE mesh, definegeometry2d polygons, DEGAS2 cells.

    python plotting/plot_geometry.py <case> [--panels mesh,polygons,cells]
                                     [--show] [--format png,pdf] [--outdir DIR]

Writes geometry.<fmt>, one panel per entry of --panels (default all three):
  mesh      UEDGE mesh (from uedata.u) and the wall file
  polygons  the polygons of input/dg.in (poly_* files) and the wall
  cells     DEGAS2 cells where neutrals are tracked (plasma/vacuum zones; solids and
            exits not drawn), with the UEDGE outer boundary
e.g. --panels mesh,cells gives the two-panel figure of plot_degas2mesh_PET_modi.py.
Replaces plot_wall.py, plot_polygons.py, plot_degas2_mesh*.py, plot_uedgemesh.py,
plot_degas2mesh_PET*.py and produce_bkplasma.py.
"""
from _common import parser, setup, dg_keyword, save, poly_files

import matplotlib.pyplot as plt
import degas2py as d2
from degas2py import plotting as dp


def draw_walls(ax, g, **kw):
    for k, (R, Z) in enumerate(g['walls']):
        dp.wall(ax, R, Z, closed=len(g['walls']) == 1, **kw)


def panel_mesh(ax, g):
    dp.uedge_mesh(ax, g['rm'], g['zm'], lw=0.2)
    draw_walls(ax, g)
    return f"UEDGE mesh {g['nx']}x{g['ny']}"


def panel_polygons(ax, g):
    draw_walls(ax, g, color='0.6', lw=0.8)
    for k, f in enumerate(poly_files(g['case'])):
        R, Z = d2.read_poly(f)
        ax.plot(R, Z, lw=1.5, ls='--' if k < 2 else '-', label=f.name)
    ax.legend(fontsize=7, loc='upper right')
    return 'polygons of dg.in'


def panel_cells(ax, g):
    dp.cell_outlines(ax, g['cells'], lw=0.1)
    draw_walls(ax, g)
    ax.plot(*g['boundary'], color='C1', lw=2, label='UEDGE outer boundary')
    ax.legend(fontsize=7, loc='upper right')
    return f"DEGAS2 cells ({len(g['cells'])})"


PANELS = {'mesh': panel_mesh, 'polygons': panel_polygons, 'cells': panel_cells}


def main():
    p = parser(__doc__)
    p.add_argument('--panels', default='mesh,polygons,cells')
    args = p.parse_args()
    case = setup(args)
    panels = args.panels.split(',')
    nx, ny, rm, zm = d2.read_uedge_mesh(dg_keyword(case, 'uedge_mesh')
                                        or case.parent / 'uedgeInfo/uedata.u')
    zt = d2.read_zone_types(case / 'output/dg.nc')
    g = dict(case=case, nx=nx, ny=ny, rm=rm, zm=zm,
             walls=d2.read_walls(dg_keyword(case, 'wallfile')),
             boundary=d2.uedge_outer_boundary(rm, zm),
             cells=[c for c in d2.read_polygons(case / 'output/polygons.nc')
                    if zt[c.zone - 1] in (d2.readers.ZN_PLASMA, d2.readers.ZN_VACUUM)])

    fig, ax = plt.subplots(1, len(panels), figsize=(3.4 * len(panels), 5.5), sharey=True,
                           squeeze=False)
    for i, (a, name) in enumerate(zip(ax[0], panels)):
        title = PANELS[name](a, g)
        a.set_title(f'({"abc"[i]}) {title}' if len(panels) > 1 else title)
        dp.label_rz(a, ylabel=i == 0)
    save(fig, case, 'geometry', args)
    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
