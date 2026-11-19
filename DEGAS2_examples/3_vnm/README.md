# 3_vnm: vacuum neutral model (vacuum region only)

DEGAS2 is used **only in the vacuum region** between the UEDGE outer boundary and the
vessel wall. Neutral atoms are launched from each segment of the UEDGE boundary,
reflect off the wall, and are counted where they cross the UEDGE boundary again.
The result is a **tele-transport matrix** that UEDGE's vacuum neutral model uses as a
boundary condition. **Build: `default`** (def2dplasma): no UEDGE plasma is read.

## Workflow

```bash
python3 scripts/make_vnm_inputs.py [--nflights 5000]   # wall+boundary file, db.in, opscript, segments.txt
../tools/run_degas2.sh .                               # DEGAS2 chain (~20 min at 500k flights)
python3 scripts/exit_matrix.py                         # -> output/transport_matrix.h5
python3 ../tools/check_reference.py .                  # z-test vs reference
```
The input files in `input/` are already generated with the reference settings
(500 000 flights per source); use `--nflights 5000` for a ~15 s test run, and rerun
the script without options to go back.

## Geometry

`scripts/make_vnm_inputs.py` builds `input/wall_+UEDGEboundary.txt` (231 points, indices 0–230):
- the first 175 points of the vessel wall `../uedgeInfo/vesselwall` (indices 0–174), then
- the UEDGE outer ("north") boundary `../uedgeInfo/uedge_northbound_R/Z` (55 nodes)
  in reverse order, closed back to the first wall point.

`input/dg.in` (no `uedge_mesh`):

| stratum | zone | made of | role |
|---|---|---|---|
| 1 | plasma (vacuum) | `wall 1 0 229` | the vacuum region, triangulated |
| 2 | solid C, recycling 1.0 | outer box + `wall 1 0 175 reverse`, `wall 1 229` | vessel wall (fully reflecting) |
| 3 | exit | `wall 1 175 229 reverse` | UEDGE boundary: absorbing |

Exit-stratum segments 2…55 are the 54 UEDGE-boundary faces.

## Plasma, sources, problem

- `input/rb.in`: trivial background (one zone, T = 1 eV, n = 1 m⁻³) = vacuum.
- `input/db.in`: 54 source groups, one per boundary segment: `puff` / `surface`,
  D atoms, `source_stratum 3`, `source_segment 2…55`, strength 1e20 /s,
  `source_nflights` 500 000.
- `input/pr.input`: test D, D2, D2+; PMI `hdesorbc_atom` (custom, in the shared `../data/`).
- `../data/` (shared with the other cases): contains `hdesorbc_atom`, which a stock
  DEGAS2 `data/` lacks. Paths inside are `../data/...`.

## Output

- `input/opscript`: `outputbrowser` tally 9 (exit current) for each source group →
  `tallies/exit_group_<g>` (current through each exit segment); tally 11 (neutral
  density) for all groups together → `tallies/neutral_density`, and for a few single
  groups → `tallies/density_group_<g>` (`--density-groups`; default the faces of
  ix = 2, 28 (top), 34 (outer midplane), 53).
- `input/segments.txt`: source group → UEDGE cell ix of the emitting face (group g = ix).
- `scripts/exit_matrix.py` → `output/transport_matrix.h5`, dataset `Mat` (54×54):
  `Mat[i, j]` = fraction of particles from segment i+2 that return through segment j+2.
  Rows sum to 1 (fully reflecting wall, the boundary is the only sink).

## Figures

All figures here come from the quick showcase run as shipped (`./run_examples.sh 3`: 5000 flights per face); see section 3.3 of
the [main README](../README.md#33-number-of-flights-monte-carlo-statistics) for runs with more flights.
Remake them with `python3 ../plotting/plot_case.py .` (written to `figures/`).

**Geometry**: (a) UEDGE mesh and vessel wall, (b) polygons of `dg.in` (vacuum, solid wall,
UEDGE domain as exit), (c) the DEGAS2 cells: only the vacuum region is tracked.

![geometry](../example_figures/3_vnm/geometry.png)

**D density in the vacuum** with all 54 faces emitting 1e20 D/s each (left), and from
four single faces (right; emitting face in magenta, common colour scale):

<img src="../example_figures/3_vnm/vnm_density_D.png" width="260" alt="vacuum density"> <img src="../example_figures/3_vnm/vnm_density_faces.png" width="560" alt="single-face densities">

**Tele-transport matrix** (row = source face, column = receiving face, index = UEDGE
ix − 1) and its row sums (= 1: every atom returns to the UEDGE boundary):

<img src="../example_figures/3_vnm/vnm_matrix.png" width="360" alt="matrix"> <img src="../example_figures/3_vnm/vnm_rowsums.png" width="380" alt="row sums">

## Reference

`reference/tallies/exit_group_*` and `reference/transport_matrix.h5`: 500 000
flights/group. Runs with fewer flights are compared statistically (rms z ≈ 1 expected).

## Known limitation

The vacuum corner at the inner end of the outer boundary (N0, where it meets vessel
point 0) is 26.7°. DEGAS2 starts surface-source flights 10 nm off the face without
checking the zone, so a start point within ~10 nm of a corner sharper than 90° can
land in the solid and that flight never ends (see `4_vnm_pfr/README.md`, which fixes
this for its strike points). This case has run more than 27 million flights without
hitting it, and it is left unchanged so that it stays identical to the validated
Donly run. If `flighttest` ever runs far longer than expected, this is the first
suspect.
