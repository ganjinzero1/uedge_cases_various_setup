# 5b_uedge_vacuum_wallrecyc: UEDGE grid + vacuum region, with wall recycling

Case [`2_uedge_vacuum`](../2_uedge_vacuum/README.md) plus **recycling of the UEDGE ion
flux through the outer and private-flux (PFR) boundaries**, put on the real vessel and
PF walls. Same geometry (`dg.in`), plasma, `pr.input` and tallies as case 2; only `db.in`
differs. **Build: `uedge`** (uedgeback). Runtime ~10 s.

Compared with [`5a_uedge_novacuum_wallrecyc`](../5a_uedge_novacuum_wallrecyc/README.md)
(same sources, wall on the UEDGE boundary) this shows the effect of the vacuum region
when wall recycling is included; compared with case 2 it shows what wall recycling adds.

## How the UEDGE boundary flux is put on the wall (the mapping)

### Why a mapping is needed

UEDGE gives the D+ current `fniy` through each face of its outer boundary (iy = 31,
54 faces) and of its PFR boundary (iy = 0, 24 faces). In 5a (geometry of case 1) these
faces *are* the wall, so each face's current recycles where it is. Here the faces are the
transparent surface between the UEDGE cells and the vacuum region, and the material
wall lies further out. Two things then force the current onto the real wall:

- a DEGAS2 `plate` source launches the incident ion *into* a material surface, and the
  neutrals come out of the wall's PMI (reflection / desorption); a transparent surface
  has no material, so no neutrals would come out;
- `defineback` does not accept a transparent plasma–plasma surface as a source segment
  at all (tested on the `plasmavacuum` surface, stratum 6: the group ends up with
  0 segments and 0 current).

UEDGE does not say where on the wall these ions arrive: its grid ends at the boundary.
**The mapping is therefore an assumption of this example, not a UEDGE result:**

> An ion that leaves the UEDGE grid through a boundary face crosses the vacuum region in
> a straight line perpendicular to the UEDGE boundary (the direction of cross-field
> transport) and recycles on the wall where that line meets it, with the same wall
> material (C, recycling coefficient 1), PMI and sheath model as on the targets.

### Which wall segments can receive the flux

Found automatically from the DEGAS2 geometry (`output/dg.nc`): all wall segments that face
a vacuum or plasma zone, minus the target faces (the targets already get the UEDGE target
flux, groups 1 and 2). They form two separate chains:

| UEDGE boundary | wall chain | `dg.in` origin | (stratum, segment) |
|---|---|---|---|
| outer (iy = 31), 54 faces | vessel wall around the main-SOL vacuum, from the top of the inner target to the corner of the outer target | `wall 1 0 174 reverse` of stratum 3, plus the two short closing lines of stratum 4 that join it to the target corners | (3, 4…177), (4, 2), (4, 79): 175 segments |
| PFR (iy = 0), 24 faces | PF wall under the private-flux vacuum, from the inner to the outer strike point (slope, floor at Z = 0.237 m, step) | `wall 1 181 193 reverse` of stratum 4 and its closing lines to the strike points | (4, 34…47): 14 segments |

Segment numbers count the sides of the `dg.in` polygon from 0 (`defineback` convention);
`defineback` prints the R, Z end points of every segment it uses in `run.log`.

### The steps (`../tools/make_wall_sources.py`)

```
   wall      ──●─────────●━━━━━━━━━━━━━━━●─────────●──    wall segments k-1, k, k+1 (● ends)
                      a' ↖               ↗ b'              a', b': where the nodes land
                           \             /
   vacuum                   \ n_a   n_b /                  n_a, n_b: node normals
                             \         /
   UEDGE boundary ────────────a───────b────────────        face i, D+ current I_i
                               face i
   UEDGE cells (plasma)
```

1. **Normals.** Every face gets its outward unit normal: perpendicular to the face,
   pointing away from its UEDGE cell. A node shared by two faces gets the average of the
   two normals. (With one normal per face, neighbouring faces would land with gaps or
   overlaps wherever the boundary bends; with the shared node normal they land next to
   each other, except where the node lines cross, see [Crossing node lines](#crossing-node-lines).)
2. **Projection.** From each node a and b, follow its normal until the first wall
   segment is hit: points a' and b'. A node that already lies on the wall stays where it
   is (here the two ends of the outer boundary, at the target corners, and the strike
   points at the ends of the PFR boundary).
3. **Splitting.** The current I_i of face i is spread uniformly over the stretch of wall
   between a' and b' (measured along the wall). Segment k receives
   I_i × (length of segment k inside [a', b']) / (length of [a', b']), and its source
   strength `F` is the sum of what it receives from all faces.
4. **Plasma values.** For the sheath energy, each segment gets Te (`T(1)`), Ti (`T(2)`)
   and the sound speed (`V_PAR`) of the UEDGE boundary cells of its faces, averaged with
   the currents it receives from them as weights.

5. **Crossings** (only where node lines cross, option `--crossings`, see below).

The total is conserved exactly: the script prints the UEDGE and the wall totals
(outer 1.3189e22 s⁻¹, PFR 6.922e20 s⁻¹). Only the current is conserved: a wall stretch is
usually longer than its face, so the flux density on the wall is lower than on the
UEDGE boundary.

### Crossing node lines

Where the UEDGE boundary bends towards the wall and the wall is further away than the
bend's radius of curvature, the node normals converge and cross before they reach the
wall. A node then lands *behind* the node before it, and the face between them lands
reversed. In this case that happens once: in the PFR next to the X-point, the line from
the X-point node (shared end of faces ix 13 and 44) crosses the lines from the far ends of
faces 44, 45 and 46. The outer boundary has no crossings. The script reports how many
nodes land behind their predecessor; there are two ways to deal with them:

| `--crossings` | what is done | effect |
|---|---|---|
| `overlap` (default) | landing points kept as projected; a reversed face uses the stretch between its two points all the same | faces overlap on the wall and their currents add there; each face keeps its own projected stretch |
| `order` | landing points forced into node order along the wall (running maximum of the position along the wall chain): a node that would land behind its predecessor is put on the predecessor's landing point | no overlaps; a squeezed face gets zero length and all its current goes to the one segment at that point |

Here the two give identical source files: faces 13 and 44–47 land within ~1 cm of
PF floor (R = 1.290–1.299 m) with either option, all on segment (4, 40). With `order`
the faces 44–46 sit on the X-point node's landing point and the lines in panel (c) of the
figure no longer cross. About 4e19 s⁻¹ is involved (6% of the PFR source). The option
matters more for other geometries, or with `--direction radial` (7 PFR nodes land
behind their predecessor; `order` moves the PFR source from 14 to 12 segments).

Test with a finer wall: in a copy of this case the PF-floor segment (4, 40) was split
into 25 pieces of ~2 mm (24 extra points in the wall file). The two options then put
the 2.9e19 s⁻¹ of faces 44–46 on different pieces (`overlap`: spread over ~1 cm;
`order`: all on the piece where the X-point node lands), while the total ion source
(7.082e22 s⁻¹) and core exit current (1.87e21 s⁻¹) agree to 0.05%, far inside the
Monte-Carlo noise.

Both are total-conserving; neither is "right": `overlap` keeps each face's own projection,
`order` keeps the order of the boundary on the wall.

### What it gives here

- Outer: 54 faces → 175 segments. The nodes move between 0 (at the target corners) and
  0.32 m (outer divertor leg, Z ≈ 0.8 m, where the vessel wall is furthest from the
  UEDGE boundary). At the outer midplane (face ix = 34) the two nodes move 4.6 and
  7.5 cm, and the face current is spread over 6 segments.
- PFR: 23 faces → 14 segments (the face ix = 1 has its ion flux pointing into the plasma
  and gives no source), nodes moved up to 0.16 m. Most of the current lands on the PF
  floor.
- Not used: the core-boundary flux (6e18 s⁻¹).

The figure `figures/wall_sources.png` (see [Figures](#figures)) shows every face, the
wall segments and a grey line from each node to where it lands; panel (c) is the PFR.

### Checking it: `input/wall_source_map.txt`

One line per UEDGE face, e.g.

```
outer 34 7.0557e+20 0.0457 0.0749 2.36532 1.64121 2.36457 1.41860  3 40 0.1851, 3 39 0.1976, ..., 3 35 0.0175
pfr 5 7.1070e+19 0.1024 0.1156 1.14618 0.24397 1.16265 0.23700  4 36 0.5026, 4 37 0.4974
```

= boundary, UEDGE cell ix, face current I_i (s⁻¹), distance moved by node a and by node b
(m), landing points a' and b' (R, Z in m), then for each receiving segment: stratum,
segment, fraction of I_i. The fractions of a face add up to 1.

### Limits of this mapping, and the alternative

- Straight lines perpendicular to the boundary; magnetic-field-line transport in the
  vacuum region (towards the targets) is not followed, and no ions are lost or created
  on the way.
- Uniform within a face: the profile on the wall is the UEDGE profile, stretched.
- `--direction radial` moves the nodes along the UEDGE radial grid lines instead. Those
  lines are not perpendicular to the flux surfaces; in the small PFR of this mesh they
  fan out from the X-point and put the inner-leg current on the outer side of the PF
  wall, so the normal is the default.
- Any other mapping can be used by writing `input/wall_source_outer.in` and
  `wall_source_pfr.in` directly (row format: `stratum`, `segment`, `F`, optionally `T(1)`,
  `T(2)`, `V_PAR`) and rerunning from the background step.

To regenerate (after the geometry step, which writes `output/dg.nc`):

```bash
../tools/run_degas2.sh . datasetup problemsetup geometry
python3 ../tools/make_wall_sources.py .          # --direction radial, --crossings order,
                                                 # --nflights N, --scale S
../tools/run_degas2.sh . background tallysetup flighttest browse
```

## Sources (`input/db.in`, five groups)

| group | type | from | current (1/s) |
|---|---|---|---|
| 1, 2 | plate, D+ → D | inner / outer target: made by uedgeback from `uedata.u` (as in case 2) | 2.75e22, 3.05e22 |
| 3 | plate, D+ → D | UEDGE outer boundary (54 faces) → 175 segments of the vessel wall (strata 3, 4) | 1.32e22 |
| 4 | plate, D+ → D | UEDGE PFR boundary (23 faces) → 14 segments of the PF wall (stratum 4) | 6.9e20 |
| 5 | recombination | made automatically from `hrecombine` (as in case 2) | 8.4e20 |

Files, generation and number of flights as in
[5a](../5a_uedge_novacuum_wallrecyc/README.md#sources-inputdbin-five-groups):
`input/wall_source_outer.in`, `wall_source_pfr.in` (current `F`, and Te, Ti, sound speed
of the UEDGE boundary cells for the sheath energy, current-weighted per segment),
`input/wall_source_map.txt` (face → segments, with the points where the faces land).

## Results (100 flights per source group, same seed)

| quantity | 2 (no wall sources) | 5b (with wall sources) | 5a (wall sources, no vacuum) |
|---|---|---|---|
| total ion source, D+ (s⁻¹) | 5.78e22 ± 11% | 7.08e22 ± 9% | 7.13e22 ± 10% |
| current incident on walls + targets, D | 1.95e23 ± 4% | 2.26e23 ± 4% | 2.38e23 ± 4% |
| current incident on walls + targets, D2 | 6.7e22 ± 9% | 7.2e22 ± 9% | 7.4e22 ± 8% |
| exit current through core, D | 9.7e20 ± 25% | 1.9e21 ± 15% | 1.4e21 ± 14% |

As in 5a, the added 1.39e22 s⁻¹ is almost all ionised.

## Figures

All figures come from the quick showcase run as shipped. Remake them with
`python3 ../plotting/plot_case.py .` (written to `figures/`).

**Wall sources** (`figures/wall_sources.png`): (a) whole machine, (b) divertor, (c) PFR.
Thin coloured lines: the UEDGE boundary faces; thick coloured lines: the wall segments
their current is recycled on (dots in (b), (c): segment ends); both coloured by D+
current per metre of length. Grey lines join each face end node to the point where it
lands on the wall.

![wall sources](../example_figures/5b_uedge_vacuum_wallrecyc/wall_sources.png)

**D atom density** (`figures/density_D.png`; `density_D2.png` for D2):

<img src="../example_figures/5b_uedge_vacuum_wallrecyc/density_D.png" width="300" alt="D density">

**Effect of wall recycling** (`figures/compare_2_uedge_vacuum_D.png`): ratio 5b / 2 on the
UEDGE grid. As in 5a, the main-SOL atom density rises by more than ten times.

![comparison with case 2](../example_figures/5b_uedge_vacuum_wallrecyc/compare_2_uedge_vacuum_D.png)

**Effect of the vacuum region with wall recycling** (`figures/compare_5a_uedge_novacuum_wallrecyc_D.png`):
ratio 5b / 5a. Without wall sources the vacuum region raised the outboard main-SOL
density by more than ten times (case 2 vs case 1); with them, both cases have a strong
main-chamber source and the ratio stays near 1, within the Monte-Carlo noise of these
short runs.

![comparison with 5a](../example_figures/5b_uedge_vacuum_wallrecyc/compare_5a_uedge_novacuum_wallrecyc_D.png)

The geometry figure (`figures/geometry.png`) is the same as for case 2.

## Reference

`reference/tallies/`: produced with the inputs as given here (2026-12-03, DEGAS2
`a235bb9` uedge build, gfortran 13). DEGAS2 is deterministic, so
`python3 ../tools/check_reference.py .` must report identical files.
