"""Readers for DEGAS2 / UEDGE files used by the example cases.

Replaces (from UEDGE/pylib):
    degas2Cell.cell               -> Cell
    readDegas2Polygons()          -> read_polygons()
    readdensityout()              -> read_density_out()     (fixed, see below)
    readmcntest()                 -> read_testdata()        (fixed number parsing)
and the blocks repeated in every plotting script:
    vessel-wall reading           -> read_wall()
    poly_* file reading           -> read_poly()
    rm/zm + north-boundary files  -> read_uedge_mesh(), uedge_outer_boundary()

netCDF files are read with netCDF4 if it is installed, otherwise with
scipy.io.netcdf_file (DEGAS2 writes classic / 64-bit-offset netCDF, which scipy reads).
"""
import re
from pathlib import Path

import numpy as np

UEDGE_STRATUM = 2000000000      # stratum label DEGAS2 gives to UEDGE-mesh cells
ZN_VACUUM, ZN_PLASMA, ZN_SOLID, ZN_EXIT = 1, 2, 3, 4   # zone types (src/zone.hweb)

_FORTRAN_EXP = re.compile(r'(?<=[0-9.])([+-]\d{3})\b')  # "0.15161023-308" -> "...E-308"


def _floats(text):
    """Parse Fortran-written numbers (handles D exponents and missing 'E')."""
    return np.array(_FORTRAN_EXP.sub(r'E\1', text.replace('D', 'E')).split(), float)


def _nc_vars(fname, names=None):
    """Return {name: numpy array} for the variables of a netCDF file."""
    try:
        import netCDF4
        with netCDF4.Dataset(fname) as d:
            names = names or list(d.variables)
            return {n: np.array(d.variables[n][:]) for n in names}
    except ImportError:
        from scipy.io import netcdf_file
        with netcdf_file(fname, 'r', mmap=False) as d:
            names = names or list(d.variables)
            return {n: np.array(d.variables[n].data).copy() for n in names}


# --------------------------------------------------------------------------- walls
def read_walls(fname):
    """All walls of a definegeometry2d wall file ("wallfile"): number of walls, then the
    number of points of each wall, then the "R Z" points, wall after wall ('#' comments
    and blank lines allowed). Returns a list of (R, Z) arrays; an empty list if fname is
    None (geometry without a wall file, e.g. 1_uedge_novacuum)."""
    if fname is None:
        return []
    tok = ' '.join(l.split('#')[0] for l in Path(fname).read_text().split('\n')).split()
    nw = int(tok[0])
    npts = [int(t) for t in tok[1:1 + nw]]
    xy = np.array(tok[1 + nw:1 + nw + 2 * sum(npts)], float).reshape(-1, 2)
    out, i = [], 0
    for n in npts:
        out.append((xy[i:i + n, 0], xy[i:i + n, 1]))
        i += n
    return out


def read_wall(fname, which=1):
    """One wall (default the first) of a wall file. Returns R, Z arrays."""
    return read_walls(fname)[which - 1]


def read_poly(fname):
    """poly_<name> file written by definegeometry2d ("print_polygon"):
    one header line, then "R Z" per line. Returns R, Z arrays."""
    rz = np.array([l.split()[:2] for l in Path(fname).read_text().split('\n')[1:] if l.strip()],
                  float)
    return rz[:, 0], rz[:, 1]


# --------------------------------------------------------------------------- UEDGE mesh
def read_uedge_mesh(uedata='uedgeInfo/uedata.u'):
    """UEDGE mesh from the file written by bbb.writemcnfile (uedata.u).

    Returns nx, ny, rm, zm with rm/zm of shape (nx, ny, 5) for the interior cells
    (UEDGE ix = 1..nx, iy = 1..ny -> index ix-1, iy-1). Vertex index 0 = centre,
    1..4 = corners (1 SW, 2 SE, 3 NW, 4 NE); a cell outline is corners [1, 2, 4, 3].
    Same values as UEDGE com.rm/com.zm[1:nx+1, 1:ny+1, :] (and the old rm/zm files).
    """
    lines = Path(uedata).read_text().split('\n')
    nx, ny = (int(v) for v in lines[1].split()[:2])
    n = nx * ny * 5
    vals, i = [], 4                   # rm, zm are the first 2*n numbers after 4 header lines
    while sum(map(len, vals)) < 2 * n:
        vals.append(_floats(lines[i])); i += 1
    a = np.concatenate(vals)
    rm = a[:n].reshape((nx, ny, 5), order='F')
    zm = a[n:2 * n].reshape((nx, ny, 5), order='F')
    return nx, ny, rm, zm


def uedge_outer_boundary(rm, zm):
    """UEDGE outer ("north", iy = ny) boundary nodes, nx+1 points.
    Same as the old uedgeInfo/uedge_northbound_R / _Z files."""
    R = np.r_[rm[:, -1, 3], rm[-1, -1, 4]]
    Z = np.r_[zm[:, -1, 3], zm[-1, -1, 4]]
    return R, Z


# --------------------------------------------------------------------------- DEGAS2 cells
class Cell:
    """One DEGAS2 polygon (from polygons.nc). Attribute names as in degas2Cell.cell:
    nPoints, zone, stratum, segment, RZ (only RZ[:nPoints] is used), UedgeGrid.
    Readers add values per species, e.g. ng, ngSD, pg, pgSD (index = test species)."""

    def __init__(self, **kw):
        self.__dict__.update(kw)

    @property
    def outline(self):
        return self.RZ[:self.nPoints]

    def __getitem__(self, k):           # cell['ng'] like the old class
        return self.__dict__[k]

    def __setitem__(self, k, v):
        self.__dict__[k] = v

    def keys(self):
        return self.__dict__.keys()

    def __repr__(self):
        return f'Cell(zone={self.zone}, stratum={self.stratum}, nPoints={self.nPoints})'


def read_polygons(fname='output/polygons.nc'):
    """List of Cell from the polygon file of definegeometry2d (polygons.nc).
    Note: polygons are not zones; a zone can consist of several polygons."""
    v = _nc_vars(fname, ['g2_num_polygons', 'g2_polygon_points', 'g2_polygon_zone',
                         'g2_polygon_stratum', 'g2_polygon_segment', 'g2_polygon_xz'])
    n = int(np.ravel(v['g2_num_polygons'])[0])
    cells = []
    for i in range(n):
        st = int(v['g2_polygon_stratum'][i])
        npt = int(v['g2_polygon_points'][i])
        cells.append(Cell(nPoints=npt, zone=int(v['g2_polygon_zone'][i]), stratum=st,
                          segment=v['g2_polygon_segment'][i, :npt],
                          RZ=v['g2_polygon_xz'][i, :npt, :], UedgeGrid=st == UEDGE_STRATUM))
    return cells


def read_zone_types(dgfile='output/dg.nc'):
    """zone_type per zone (index 0 = zone 1): 1 vacuum, 2 plasma, 3 solid, 4 exit."""
    return np.asarray(_nc_vars(dgfile, ['zone_type'])['zone_type']).astype(int)


# --------------------------------------------------------------------------- density.out
def read_density_out(cells, fname='density.out', dgfile='output/dg.nc', species=None):
    """Read density.out (written by flighttest) into the cells.

    Format: for each test species except "0", one line per zone of type *plasma*,
    in zone-number order: ix iy density rel.sd pressure rel.sd 0 0
    (ix, iy = UEDGE indices, 0 for triangles). Zones of type *vacuum*
    (new_zone vacuum) are not written: use new_zone plasma for vacuum regions
    whose density you want (as 2_uedge_vacuum does).

    Sets cell.ng, ngSD, pg, pgSD (arrays over species) for every cell whose zone is
    a plasma zone; other cells get NaN. Returns the number of species.

    The old readdensityout() assigned lines to cells by position among the cells
    of the given strata. That only works if every zone is one polygon and the
    plasma cells come first (true for the VNM case, NOT for 2_uedge_vacuum:
    there it gave wrong values for most cells and miscounted the species).
    """
    zt = read_zone_types(dgfile)
    plasma = np.where(zt == ZN_PLASMA)[0] + 1            # zone numbers, ascending
    d = _floats(Path(fname).read_text()).reshape(-1, 8)
    nz = len(plasma)
    if len(d) % nz:
        raise ValueError(f'{fname}: {len(d)} lines is not a multiple of {nz} plasma zones')
    nsp = len(d) // nz
    row = {z: k for k, z in enumerate(plasma)}
    for c in cells:
        if c.zone in row:
            idx = row[c.zone] + nz * np.arange(nsp)
            c.ng, c.ngSD, c.pg, c.pgSD = d[idx, 2], d[idx, 3], d[idx, 4], d[idx, 5]
        else:
            c.ng = c.ngSD = c.pg = c.pgSD = np.full(nsp, np.nan)
    return nsp


def set_zone_values(cells, values, name):
    """Attach a per-zone array (index 0 = zone 1, e.g. from a zone tally) to the cells."""
    for c in cells:
        setattr(c, name, values[c.zone - 1])


# --------------------------------------------------------------------------- testdata.out
def read_testdata(fname='testdata.out'):
    """testdata.out (flighttest, UEDGE format; as UEDGE bbb.readmcntest reads it).

    Returns dict with species (list), and nmc, tmc, fnmcx, fnmcy, fnmcz of shape
    (nx+2, ny+2, nsp) on the UEDGE index grid (guard cells zero), like UEDGE.
    """
    lines = Path(fname).read_text().split('\n')
    nx, ny, nsp = (int(v) for v in lines[0].split()[:3])
    species = [lines[1 + i].split()[0] for i in range(nsp)]
    a = _floats(' '.join(lines[1 + nsp:]))
    n2 = nx * ny * nsp * 2
    if a.size != nx * ny * nsp * 5:
        raise ValueError(f'{fname}: {a.size} values, expected {nx * ny * nsp * 5}')
    nt = a[:n2].reshape((nx, ny, 2, nsp), order='F')
    fl = a[n2:].reshape((nx, ny, 3, nsp), order='F')
    out = {'species': species, 'nx': nx, 'ny': ny}
    for k, arr, j in (('nmc', nt, 0), ('tmc', nt, 1), ('fnmcx', fl, 0), ('fnmcy', fl, 1),
                      ('fnmcz', fl, 2)):
        g = np.zeros((nx + 2, ny + 2, nsp))
        g[1:nx + 1, 1:ny + 1, :] = arr[:, :, j, :]
        out[k] = g
    return out
