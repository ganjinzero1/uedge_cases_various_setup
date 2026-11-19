# degas2py: reading and plotting DEGAS2 results

A small Python package used by `plotting/` and `3_vnm/scripts/`. Needs `numpy`,
`matplotlib`, `h5py` (VNM matrices) and either `netCDF4` or `scipy` (DEGAS2 writes
classic netCDF, which `scipy.io.netcdf_file` reads).

```python
import sys; sys.path.insert(0, 'DEGAS2_examples/pylib')
import degas2py as d2

cells = d2.read_polygons('2_uedge_vacuum/output/polygons.nc')       # list of Cell
d2.read_density_out(cells, '2_uedge_vacuum/density.out', '2_uedge_vacuum/output/dg.nc')
t = d2.read_tally('2_uedge_vacuum/tallies/neutral_density')          # any outputbrowser file
nD = t.zone_values('D')                                               # per zone
nx, ny, rm, zm = d2.read_uedge_mesh('uedgeInfo/uedata.u')
M = d2.vnm.exit_matrices('3_vnm/tallies', d2.vnm.source_strengths('3_vnm/input/db.in'))
```

| module | contents |
|---|---|
| `readers.py` | `read_wall`, `read_poly`, `read_uedge_mesh`, `uedge_outer_boundary`, `Cell`, `read_polygons`, `read_zone_types`, `read_density_out`, `set_zone_values`, `read_testdata` |
| `tally.py` | `read_tally` → `Tally` (name, species, test species, tables or columns, sectors, zones, `by_species`, `zone_values`) |
| `vnm.py` | `source_strengths`, `exit_matrices` (`Mat_D0`, `Mat_D2`, `Mat_Dtot`), `write_h5`, `read_h5`; for the VNM input generators `showcase_faces` and `density_opscript` (density output of single faces) |
| `plotting.py` | `cell_patches`, `cell_outlines`, `uedge_mesh`, `wall`, `select`, `label_rz` |

## Where the old modules and scripts went

From `UEDGE/pylib/`. The four modules there were also fixed in place on 2026-11-12, with the same function names and arguments, so old scripts give correct results. Backup: `~/backups/degas2_plotting_2026-11-12/`.

| old | new | change |
|---|---|---|
| `degas2Cell.cell` | `readers.Cell` | same attribute names (`nPoints`, `zone`, `stratum`, `segment`, `RZ`, `UedgeGrid`, `ng`, `pg`, ...) |
| `degas2Cell.patch()` | `plotting.cell_patches()` | takes the values directly instead of a variable name, so it works for any quantity |
| `readDegas2Polygons()` | `readers.read_polygons()` | no hard-coded `sys.path`; scipy fallback when `netCDF4` is missing |
| `readdensityout()` | `readers.read_density_out()` | **bug fixed**, see below |
| `readmcntest()` | `readers.read_testdata()` | handles Fortran numbers without `E` (`0.15161023-308`), which crashed the old reader |
| `rm`, `zm`, `uedge_northbound_R/Z` files | `read_uedge_mesh()`, `uedge_outer_boundary()` | read from `uedata.u` (identical values), no extra files |

From the case `plotting/` folders (Donly, standard_TRIM, LDRD `degas2_run`):

Each of those folders now has `plotting/make_plots.sh`, which runs the scripts below
(old scripts in `plotting/old_scripts/`, old figures in `plotting/old_figures/`).

| old script(s) | new |
|---|---|
| `plot_wall.py`, `plot_polygons.py`, `plot_degas2_mesh.py`, `plot_degas2_mesh_oneyear_review.py`, `plot_uedgemesh.py`, `plot_degas2mesh_PET(_modi).py`, `scripts_produce_input/produce_bkplasma/` | `plotting/plot_geometry.py` |
| `plot_density_halo.py` | `plotting/plot_density.py` |
| `read_tally_exitcurrent.py`, `plot_transportmatrix.py`, `plot_transportmatrix_PET(_modi).py`, `plot_transportmatrix_directfrom_degas2output.py` | `tally.py`, `vnm.py`, `3_vnm/scripts/exit_matrix.py`, `plotting/plot_vnm_matrix.py` |
| `scripts_produce_input/*` (wall + boundary, puff sources, opscript, degas2.in, data paths) | `3_vnm/scripts/make_vnm_inputs.py`, relative `../data/` paths |

## The `readdensityout` bug

`density.out` has one line per zone of type *plasma* (per test species, zones in
increasing order). The old function assigned line *i* to polygon *i* of the cells in the
given strata. That is only right when every zone is a single polygon and those cells
come first in `polygons.nc`:

- **VNM case (Donly)**: true, the old results are correct.
- **2_uedge_vacuum (LDRD)**: false. 4930 polygons form 4623 zones, of which 2822 are plasma
  zones, but the old function counted 2875 cells. It then inferred 2 species instead
  of 3 and gave the right D density for only 334 of 2875 cells. **Density plots made with
  `plot_density_halo.py` for the LDRD case are wrong.**

`read_density_out` maps by zone number (zone types from `dg.nc`). Its densities agree
with the independent `neutral_density` tally to the 5 printed digits, for D, D2 and D2+.

Note: zones of type `vacuum` (`new_zone vacuum`) are not written to `density.out`.
That is why `2_uedge_vacuum` defines its vacuum regions as `new_zone plasma`.
