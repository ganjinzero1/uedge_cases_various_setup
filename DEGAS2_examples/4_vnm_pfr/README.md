# 4_vnm_pfr: vacuum neutral model for the outer wall AND the private-flux region

Same model as `3_vnm` (D atoms launched from each UEDGE-boundary face, re-emitted at the
wall as D atoms by `hdesorbc_atom`, counted where they cross the UEDGE boundary again),
with the **private-flux region (PFR)** below the X-point added as a second, separate
vacuum region. It gives the two tele-transport matrices UEDGE's VNM uses:
`bbb.cftelematrix[1]` (outer wall, 54×54) and `bbb.cftelematrix[0]` (PFR, 24×24).
**Build: `default`** (def2dplasma). `3_vnm` stays the outer-wall-only reference case.

## Workflow

```bash
python3 scripts/make_vnm_inputs.py [--nflights 5000]  # walls, dg.in, db.in, opscript, segments.txt
../tools/run_degas2.sh .                              # ~23 min at 500k flights, ~1 min at 5000
python3 scripts/check_segments.py                     # each source launches from the intended face
python3 scripts/exit_matrix.py                        # -> output/transport_matrix.h5
python3 ../tools/check_reference.py .                 # z-test of both blocks vs reference
python3 ../plotting/plot_case.py .                    # all figures -> figures/
```
`input/` holds the reference settings (500 000 flights per source).
`../run_examples.sh 4` runs a 5000-flight test and restores them afterwards.

## Geometry

Built by `scripts/make_vnm_inputs.py` from `../uedgeInfo/uedata.u` and `../uedgeInfo/vesselwall`
into `input/walls_vnm_pfr.txt` (3 walls):

| wall | points |
|---|---|
| 1 | vessel wall 0–174 + UEDGE outer boundary (reversed) + closing point; identical to the wall file of `3_vnm` |
| 2 | inner target (top → bottom), PFR boundary (iy = 0, ix = 1–13 and 44–54, through the cut), outer target (bottom → top) |
| 3 | PF wall: vessel wall points 181–193 (as the PFR polygon of `2_uedge_vacuum`), plus graded points on the two straight joins to the strike points |

| stratum | zone | polygon |
|---|---|---|
| 1 | plasma (vacuum) | SOL vacuum, `wall 1 0 229` (as `3_vnm`) |
| 2 | solid C, recycling 1 | bounding box above the targets (as `3_vnm`) |
| 3 | exit | UEDGE domain: outer boundary, inner target, PFR boundary, outer target |
| 4 | plasma (vacuum) | PFR vacuum: PFR boundary + PF wall |
| 5 | solid C, recycling 1 | below the targets and the PF wall |

**Strike-point corners (important).** A surface source in DEGAS2 starts each flight
10 nm (`geom_epsilon`) along the face normal from a random point on the face, and the
check that this point is still in the source zone is disabled (`sources.web`, for
speed). Where the vacuum corner at the end of a source face is sharper than 90°, a
start point within ~10 nm of the corner can fall into the solid on the other side;
that flight never ends (`flighttest` loops in `particle_track`). In the PFR the
corners at the strike points are 37.6° (outer) and 63.6° (inner): about one flight in
a few million hung, so 100k+ flights/group never finished. The debug build of DEGAS2
reports it as `Assertion failed (flight.web): zn_type(...)==zn_vacuum || ...zn_plasma`.
`make_vnm_inputs.py` therefore adds one wall point 0.1 mm from each strike point
(`corner_relief`), which opens both corners to 120° and cuts a 0.1 mm notch out of the
solid below. The joins from there to the PF wall carry graded points (`graded`), so the
triangles next to the notch stay reasonable (smallest PFR angle ~6°).

Unlike `3_vnm`, the exit is the UEDGE domain only (in `3_vnm` it also covers everything
below the targets, so the PFR is part of the exit there).

## Sources and numbering

78 source groups, one D puff (1e20 /s) per boundary face, all on exit stratum 3:
groups 1–54 = outer-boundary faces ix = 1…54, groups 55–78 = PFR faces
ix = 1…13, 44…54. `input/segments.txt` lists group → region, UEDGE ix, exit segment.
Segment numbers follow the side order of the exit polygon (side *s* → segment *s*+1);
`scripts/check_segments.py` verifies all 78 against `output/polygons.nc`.

## Density output

`input/opscript` also writes the neutral density (tally 11): all 78 faces emitting →
`tallies/neutral_density`, and single faces → `tallies/density_group_<g>`
(`make_vnm_inputs.py --density-groups`; default the outer-boundary faces of ix = 2, 28,
34, 53 and the PFR faces of ix = 7 and 49, groups 61 and 73).

## Output: `output/transport_matrix.h5`

Rows = source face, columns = receiving face, normalised by the source strength.

| dataset | |
|---|---|
| `Mat_D0`, `Mat_D2`, `Mat_Dtot`, `Mat` (= `Mat_D0`) | outer wall, 54×54, same names as `3_vnm` |
| `Mat_pf_D0`, `Mat_pf_D2`, `Mat_pf_Dtot` | PFR, 24×24, rows/columns ix = 1…13, 44…54 |

`Mat_D2` is zero here (atoms are re-emitted as atoms). UEDGE reads `Mat_Dtot`. In UEDGE's
indexing, the PFR rows/columns map to `cftelematrix[0, ix, ix', 0]` with ix = 1…ixpt1,
ixpt2+1…nx.

`exit_matrix.py` checks that:
- every row sums to 1 (fully recycling walls, the UEDGE boundary is the only sink);
- the outer-wall ↔ PFR blocks are exactly zero (the regions are separated by the
  targets and the UEDGE domain);
- all launched atoms return through the UEDGE boundary.

## Validation

- **Outer wall = `3_vnm`, bit for bit.** At 500k flights the outer-wall matrix is
  identical to the `3_vnm` reference (its 54 source groups come first and see the same
  random numbers and the same SOL geometry). Adding the PFR changes nothing there.
- Every row sums to 1, the outer-wall <-> PFR blocks are exactly 0, and every launched
  atom returns through the UEDGE boundary.
- PFR vs the geometric (view-factor) matrix `pf_lowres_telematrix99.h5` used in earlier
  UEDGE runs (transposed to row = source): similar structure (element correlation 0.80,
  mean |difference| 0.010), single elements differ by up to 0.43. Row sums are 1 here and
  0.983–0.991 there (albedo 0.99).
- Run time at 500k flights/group: 22.5 min (serial).

## Figures

All figures here come from the quick showcase run as shipped (`./run_examples.sh 4`: 5000 flights per face); see section 3.3 of
the [main README](../README.md#33-number-of-flights-monte-carlo-statistics) for runs with more flights.
Remake them with `python3 ../plotting/plot_case.py .` (written to `figures/`).

**Geometry**: (a) UEDGE mesh and vessel wall, (b) polygons of `dg.in` (SOL vacuum, PFR
vacuum, solid walls, UEDGE domain as exit), (c) the DEGAS2 cells of the two vacuum regions.

![geometry](../example_figures/4_vnm_pfr/geometry.png)

**D density in the vacuum** with all 78 faces emitting 1e20 D/s each:

<img src="../example_figures/4_vnm_pfr/vnm_density_D.png" width="300" alt="vacuum density">

**Single emitting faces** (magenta), four on the outer boundary and one PFR face per
divertor leg; atoms from the PFR faces stay in the PFR region:

![single-face densities](../example_figures/4_vnm_pfr/vnm_density_faces.png)

**Tele-transport matrices**, outer wall (54×54, = `3_vnm`) and PFR (24×24; index 0–12 =
ix 1–13 of the inner leg, 13–23 = ix 44–54 of the outer leg):

<img src="../example_figures/4_vnm_pfr/vnm_matrix.png" width="360" alt="outer-wall matrix"> <img src="../example_figures/4_vnm_pfr/vnm_matrix_pf.png" width="360" alt="PFR matrix">

## Reference

`reference/tallies/exit_group_*` and `reference/transport_matrix.h5`: 500 000 flights/group.
