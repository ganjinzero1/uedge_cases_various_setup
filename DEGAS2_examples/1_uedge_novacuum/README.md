# 1_uedge_novacuum: DEGAS2 on the UEDGE grid only (no vacuum region)

Neutral transport restricted to the UEDGE grid (`uedge_mesh`): everything outside the
grid is solid, so a neutral that reaches a grid boundary is reflected / re-emitted there
(recycling coefficient 1) or, at the core boundary, removed. Same UEDGE solution
(`nomol_tg_lores`, 54×31), plasma, sources, `pr.input` and tallies as `2_uedge_vacuum`;
only `dg.in` differs. **Build: `uedge`** (uedgeback). Runtime ~10 s.

This is the geometry closest to what UEDGE's fluid neutral model sees (wall BCs applied
directly on the grid boundary), so it is the natural DEGAS2 reference for kinetic-vs-fluid
neutral comparisons without the extra physics of a vacuum region.

[`5a_uedge_novacuum_wallrecyc`](../5a_uedge_novacuum_wallrecyc/README.md) is this case plus
recycling of the UEDGE ion flux through the outer and PFR boundaries.

## Geometry (`input/dg.in`)

| stratum | zone | made of | role |
|---|---|---|---|
| UEDGE cells | plasma | `uedge_mesh ../uedgeInfo/uedata.u` | plasma region (54×31) |
| 1 | solid C, recycling 1.0 | `outer 0 1 2 3` + `edge * 31 31 reverse` | main-chamber wall on the UEDGE outer boundary (iy = 31) |
| 2 | solid C, recycling 1.0 | `edge 0 13 0 0`, `edge 44 44 0 0 xcut`, `edge 44 54 0 0`, closed by the straight line between the strike points | PFR wall on the PFR boundary (iy = 0) |
| 3 | solid C, recycling 1.0 | `outer 3 0` + `edge 0 0 * reverse` + `edge 54 54 *` | inner and outer targets (ix = 0, ix = 54) and the box below them |
| 4 | exit | `edge 14 43 0 0` | core boundary (absorbing) |

- No wall file: all polygons are built from mesh edges and the corners of the
  universal cell (`bounds 0.75 2.5 0.0 3.1`, same as case 2).
- The straight closing lines (strike point to strike point, target ends to box
  corners) were checked not to cross the grid for this mesh (`figures/geometry.png`).
  For another mesh, check `plotting/plot_geometry.py` before running.
- Sectors on the grid boundary take the stratum of the adjacent solid polygon, so the
  wall tallies separate main wall (1), PFR (2) and targets (3).
- Uedgeback finds the plate-recycling sources by coordinate (`lookup_sector`), not by
  stratum, so any stratum numbering works.

**Pitfall:** `material`, `recyc_coef` and `temperature` are polygon properties and are
parsed only **inside** a `new_polygon` block (they then carry over to later polygons).
Written between `new_zone solid` and `new_polygon`, they are silently ignored: the
polygon keeps material 0 and every surface absorbs. The symptom is that
"total current emitted from wall" is 0 and there is almost no ionisation.

## Variants

- Absorbing walls (e.g. for a pumped boundary, or to mimic a UEDGE albedo < 1): set
  `recyc_coef` < 1 on stratum 1 and/or 2. `recyc_coef 0` = pure sink (the DEGAS2
  manual recommends a solid with R = 0 rather than an exit zone for this).
- Different material: `material` must be in `../data/materials.input` and have PMI data
  in `pr.input` (see section 5 of `../README.md`).

## Output (`input/bscript_std` → `tallies/`)

Same files as case 2 except `total_pv_current`, which needs the `plasmavacuum`
diagnostic. Without that diagnostic the tally numbers from 11 on are one lower than in
case 2, so this case has its own `bscript_std` (tallies 1–10, 11 = neutral density,
15 = neutral pressure, 16 = ion source rate, 17 = total ion source rate by reaction,
19 = total ion source rate). Line 2 of each file gives the tally name.

## Comparison with 2_uedge_vacuum (100 flights per source group, same seed)

| quantity | 1 (no vacuum) | 2 (vacuum) |
|---|---|---|
| total ion source, D+ (s⁻¹) | 5.87e22 ± 12% | 5.78e22 ± 11% |
| current incident on walls + targets, D | 2.07e23 ± 4% | 1.95e23 ± 4% |
| current incident on walls + targets, D2 | 7.2e22 ± 8% | 6.7e22 ± 9% |
| exit current through core, D | 1.5e20 ± 27% | 9.7e20 ± 25% |

With recycling coefficient 1 everywhere, the only sinks are ionisation and the core
boundary, so in both cases nearly all of the plate flux is ionised. The difference is
where that happens. These are short runs: uedgeback creates the plate-recycling groups
with 100 flights each; for real comparisons raise that number with
`../tools/set_nflights.py` (section 3.3 of the main README).

## Figures

All figures here come from the quick showcase run as shipped (100 flights per target source); see section 3.3 of
the [main README](../README.md#33-number-of-flights-monte-carlo-statistics) for runs with more flights.
Remake them with `python3 ../plotting/plot_case.py .` (written to `figures/`).

**Geometry**: (a) UEDGE mesh, (b) polygons of `dg.in` (solid strata 1–3 and the core exit),
(c) the DEGAS2 cells, which here are exactly the UEDGE cells.

![geometry](../example_figures/1_uedge_novacuum/geometry.png)

**D atom density** (`figures/density_D.png`; `density_D2.png` for D2):

<img src="../example_figures/1_uedge_novacuum/density_D.png" width="300" alt="D density">

**Comparison with `2_uedge_vacuum`** (`figures/compare_2_uedge_vacuum_D.png`, made when both
cases have been run): D density in both cases on the same scale and the ratio
case 2 / case 1. In the divertor the ratio scatters around 1 (MC noise at 100 flights).
On the outboard main-SOL side it is above 10, because there the atoms of case 2 arrive
through the vacuum region, which case 1 does not have.

![comparison](../example_figures/1_uedge_novacuum/compare_2_uedge_vacuum_D.png)

## Reference

`reference/tallies/`: produced with the inputs as given here (2026-11-18, DEGAS2
`a235bb9` uedge build, gfortran 13). DEGAS2 is deterministic, so
`python3 ../tools/check_reference.py .` must report 15/15 identical files.
