"""Plot helpers for DEGAS2 cells, the UEDGE mesh and walls.

Replaces degas2Cell.patch() and the plotting blocks repeated in the old scripts.
All functions draw into a given matplotlib Axes and return what they drew.
"""
import numpy as np
import matplotlib.colors as mcolors
from matplotlib.collections import PolyCollection, LineCollection

from .readers import UEDGE_STRATUM


def select(cells, strata=None, uedge=True):
    """Cells of the given strata (None = all); uedge=True also keeps UEDGE-mesh cells."""
    keep = set(strata) if strata is not None else None
    return [c for c in cells
            if (keep is None or c.stratum in keep) or (uedge and c.stratum == UEDGE_STRATUM)]


def cell_patches(ax, cells, values, log=False, vmin=None, vmax=None, cmap='jet', **kw):
    """Filled cells coloured by values (one per cell; NaN cells are skipped).
    Replaces degas2Cell.patch(cells, var, stratum, log, crange)."""
    values = np.asarray(values, float)
    ok = np.isfinite(values) & ((values > 0) if log else True)
    polys = [c.outline for c, m in zip(cells, ok) if m]
    norm = (mcolors.LogNorm if log else mcolors.Normalize)(vmin=vmin, vmax=vmax)
    pc = PolyCollection(polys, array=values[ok], cmap=cmap, norm=norm,
                        edgecolors='face', linewidths=0.1, **kw)
    ax.add_collection(pc)
    ax.autoscale_view()
    ax.set_aspect('equal')
    return pc


def cell_outlines(ax, cells, color='k', lw=0.1, **kw):
    """Cell edges (DEGAS2 mesh)."""
    lc = LineCollection([np.vstack([c.outline, c.outline[:1]]) for c in cells],
                        colors=color, linewidths=lw, **kw)
    ax.add_collection(lc)
    ax.autoscale_view()
    ax.set_aspect('equal')
    return lc


def uedge_mesh(ax, rm, zm, color='k', lw=0.2, **kw):
    """UEDGE cell outlines from rm, zm (nx, ny, 5) as returned by read_uedge_mesh()."""
    order = [1, 2, 4, 3, 1]
    segs = [np.column_stack([rm[ix, iy, order], zm[ix, iy, order]])
            for ix in range(rm.shape[0]) for iy in range(rm.shape[1])]
    lc = LineCollection(segs, colors=color, linewidths=lw, **kw)
    ax.add_collection(lc)
    ax.autoscale_view()
    ax.set_aspect('equal')
    return lc


def wall(ax, R, Z, closed=True, **kw):
    """Vessel wall (or any R, Z polyline)."""
    R, Z = np.asarray(R), np.asarray(Z)
    if closed:
        R, Z = np.r_[R, R[:1]], np.r_[Z, Z[:1]]
    kw.setdefault('color', 'C0')
    kw.setdefault('lw', 1)
    return ax.plot(R, Z, **kw)


def label_rz(ax, ylabel=True):
    ax.set_xlabel('R (m)')
    if ylabel:
        ax.set_ylabel('Z (m)')
