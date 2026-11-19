"""degas2py: read and plot DEGAS2 results of the example cases.

    readers   wall, poly_* files, UEDGE mesh (uedata.u), polygons.nc, density.out,
              testdata.out
    tally     outputbrowser ASCII tally files (all layouts)
    vnm       tele-transport matrices from the VNM exit tallies
    plotting  cells coloured by a value, DEGAS2/UEDGE meshes, walls

Use from a script in this repository:
    import sys; sys.path.insert(0, '<repo>/DEGAS2_examples/pylib')
    import degas2py as d2
"""
from .readers import (Cell, read_wall, read_walls, read_poly, read_uedge_mesh, uedge_outer_boundary,
                      read_polygons, read_zone_types, read_density_out, set_zone_values,
                      read_testdata, UEDGE_STRATUM)
from .tally import Tally, read_tally
from . import vnm, plotting

__all__ = ['Cell', 'read_wall', 'read_walls', 'read_poly', 'read_uedge_mesh', 'uedge_outer_boundary',
           'read_polygons', 'read_zone_types', 'read_density_out', 'set_zone_values',
           'read_testdata', 'UEDGE_STRATUM', 'Tally', 'read_tally', 'vnm', 'plotting']
