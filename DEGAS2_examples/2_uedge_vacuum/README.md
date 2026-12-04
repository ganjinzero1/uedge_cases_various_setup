# 2_uedge_vacuum: DEGAS2 on the UEDGE grid with vacuum regions

Neutral transport on the UEDGE grid (`uedge_mesh`) extended by the vacuum regions
between the grid and the vessel wall. The plasma background and the plate-recycling
sources come from the UEDGE solution. **Build: `uedge`** (uedgeback).

[`5b_uedge_vacuum_wallrecyc`](../5b_uedge_vacuum_wallrecyc/README.md) is this case plus
recycling of the UEDGE ion flux through the outer and PFR boundaries (put on the vessel
and PF walls).

## Geometry (`input/dg.in`)

| stratum | zone | made of | role |
|---|---|---|---|
| UEDGE cells | plasma | `uedge_mesh ../uedgeInfo/uedata.u` | plasma region (54×31) |
| 1 | plasma (vacuum) | `edge * 31 31 reverse` (UEDGE outer boundary) + `wall 1 0 174` | main-SOL vacuum |
| 6 | (aux of 1) | `edge * 31 31` | diagnostic `plasmavacuum` surface: flux plasma ↔ vacuum |
| 2 | plasma (vacuum) | `edge 0 13 0 0`, `edge 44 44 0 0 xcut`, `edge 44 54 0 0`, `wall 1 181 193` | PFR vacuum |
| 3 | solid C, recycling 1.0 | `outer 0 1 2 3` + `wall 1 0 174 reverse` | vessel wall above divertor |
| 4 | solid C, recycling 1.0 | outer box, targets (`edge 0 0 *`, `edge 54 54 *`), PF wall | targets + PF wall |
| 5 | exit | `edge 14 43 0 0` | core boundary (absorbing) |

- `../uedgeInfo/vesselwall` (shared): wall file (`1`, number of points, then `R Z` per line).
- `bounds 0.75 2.5 0.0 3.1`: R/Z box enclosing the geometry.

## Plasma and sources

- `input/rb.in`: `uedge_file ../uedgeInfo/uedata.u` (written by UEDGE `bbb.writemcnfile`),
  ion species list, `polygon_file`.
- `input/db.in` contains only `plasma_file`: uedgeback creates the **plate-recycling
  source groups automatically** from the UEDGE ion fluxes. Further sources (puffs) may
  be added after the `plasma_file` line.
- The `C+…C+6` warnings from `defineback` are expected (no carbon in `pr.input`).

## Problem (`input/pr.input`)

Test species D, D2, D2+; background e, D+; atomic + molecular reactions (ionisation,
CX, recombination, D–D/D–D2 elastic, H2 dissociation chain); materials C, Mo;
PMI `dreflc hdesorbc h2desorbc`.

## Output (`input/bscript_std` → `tallies/`)

Wall currents (incident/emitted, total, energy, spectra), exit current, total pv current
(through the diagnostic surface), neutral density, neutral pressure, ion source rate,
total ion source rate (+ by reaction). The tally numbers in `bscript_std` include the
+1 shift caused by the `plasmavacuum` diagnostic (tally 11).

## Figures

All figures here come from the quick showcase run as shipped (100 flights per target source); see section 3.3 of
the [main README](../README.md#33-number-of-flights-monte-carlo-statistics) for runs with more flights.
Remake them with `python3 ../plotting/plot_case.py .` (written to `figures/`).

**Geometry**: (a) UEDGE mesh and vessel wall, (b) polygons of `dg.in` (SOL and PFR
vacuum, solid wall, targets, core exit), (c) the DEGAS2 cells: UEDGE cells plus the
triangulated vacuum regions.

![geometry](../example_figures/2_uedge_vacuum/geometry.png)

**Neutral densities**, D atoms and D2 molecules, on the UEDGE grid and in the vacuum
regions (dashed: UEDGE outer boundary):

<img src="../example_figures/2_uedge_vacuum/density_D.png" width="300" alt="D density"> <img src="../example_figures/2_uedge_vacuum/density_D2.png" width="300" alt="D2 density">

## Reference

`reference/tallies/`: produced with the inputs as given here (bit-identical to the
original run of this case on an older build). `python3 ../tools/check_reference.py .`
