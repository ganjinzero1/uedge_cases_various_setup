# 5a_uedge_novacuum_wallrecyc: UEDGE grid only, with wall recycling

Case [`1_uedge_novacuum`](../1_uedge_novacuum/README.md) plus **recycling of the UEDGE ion
flux through the outer and private-flux (PFR) boundaries**. Same geometry (`dg.in`),
plasma, `pr.input` and tallies as case 1; only `db.in` differs. **Build: `uedge`**
(uedgeback). Runtime ~10 s.

The wall is the UEDGE boundary itself, so every UEDGE boundary face is one wall
segment and its ion current goes onto that segment without any mapping, the way
M. Rensink set up the wall sources of his FNSF cases. Together with case 1 this shows
what wall recycling adds; with [`5b_uedge_vacuum_wallrecyc`](../5b_uedge_vacuum_wallrecyc/README.md)
(the same sources with a vacuum region) it shows the effect of the vacuum region when
wall recycling is included.

## Sources (`input/db.in`, five groups)

| group | type | from | current (1/s) |
|---|---|---|---|
| 1, 2 | plate, D+ → D | inner / outer target: made by uedgeback from the target fluxes in `uedata.u` (as in case 1) | 2.75e22, 3.05e22 |
| 3 | plate, D+ → D | UEDGE outer boundary (iy = 31): 54 faces → 54 segments of stratum 1 | 1.32e22 |
| 4 | plate, D+ → D | UEDGE PFR boundary (iy = 0, ix 1–13 and 44–54): 23 faces → segments of stratum 2 | 6.9e20 |
| 5 | recombination | made automatically from `hrecombine` in `pr.input` (as in case 1) | 8.4e20 |

- Groups 3 and 4 are `plate` sources: the strength is the **incident D+ current** on each
  segment, and the carbon wall turns it into D atoms (reflection) and D2 (desorption)
  through the PMI of `pr.input`, exactly as for the targets.
- `input/wall_source_outer.in` and `wall_source_pfr.in` (defineback row format) give per
  segment the current `F` and `T(1)` = Te, `T(2)` = Ti, `V_PAR` = sound speed of the UEDGE
  boundary cell, from which defineback computes the sheath energy of the incident ions.
- One PFR face (ix = 1) has its UEDGE ion flux pointing into the plasma, so it gives no
  source; the core boundary flux (6e18 1/s) is not used.
- `input/wall_source_map.txt` lists which face went to which segment.

The source files are generated, and kept here so that the case runs without UEDGE:

```bash
# once, needs UEDGE + uetools (writes ../uedgeInfo/uedge_wall_fluxes.txt, already there)
python3 ../tools/uedge_wall_fluxes.py ~/path/to/nomol_tg_lores
# after the geometry step (needs output/dg.nc):
../tools/run_degas2.sh . datasetup problemsetup geometry
python3 ../tools/make_wall_sources.py .            # --nflights N, --scale S
../tools/run_degas2.sh . background tallysetup flighttest browse
```

The target groups get 100 flights each (fixed in uedgeback; raise them with
`../tools/set_nflights.py`), the wall groups `source_nflights` from
`make_wall_sources.py --nflights` (default 100). See section 3.3 of the
[main README](../README.md#33-number-of-flights-monte-carlo-statistics).

## Results (100 flights per source group, same seed)

| quantity | 1 (no wall sources) | 5a (with wall sources) |
|---|---|---|
| total ion source, D+ (s⁻¹) | 5.87e22 ± 12% | 7.13e22 ± 10% |
| current incident on walls + targets, D | 2.07e23 ± 4% | 2.38e23 ± 4% |
| current incident on walls + targets, D2 | 7.2e22 ± 8% | 7.4e22 ± 8% |
| exit current through core, D | 1.5e20 ± 27% | 1.4e21 ± 14% |

The ion source grows by 1.3e22 s⁻¹, nearly all of the added 1.39e22 s⁻¹: the walls
recycle everything, so the only sinks are ionisation and the core boundary. The wall
source sits next to the main plasma, so about ten times more atoms reach the core.

## Figures

All figures come from the quick showcase run as shipped. Remake them with
`python3 ../plotting/plot_case.py .` (written to `figures/`).

**Wall sources** (`figures/wall_sources.png`): UEDGE boundary faces and the wall segments
they recycle on, coloured by D+ current per metre. Here faces and segments coincide.

![wall sources](../example_figures/5a_uedge_novacuum_wallrecyc/wall_sources.png)

**D atom density** (`figures/density_D.png`; `density_D2.png` for D2):

<img src="../example_figures/5a_uedge_novacuum_wallrecyc/density_D.png" width="300" alt="D density">

**Effect of wall recycling** (`figures/compare_1_uedge_novacuum_D.png`): D density of
case 1 and of this case, and the ratio 5a / 1. In the main SOL the wall source raises the
atom density by more than ten times; in the divertor, which the target sources dominate,
the ratio stays around 1.

![comparison with case 1](../example_figures/5a_uedge_novacuum_wallrecyc/compare_1_uedge_novacuum_D.png)

The geometry figure (`figures/geometry.png`) is the same as for case 1.

## Reference

`reference/tallies/`: produced with the inputs as given here (2026-12-03, DEGAS2
`a235bb9` uedge build, gfortran 13). DEGAS2 is deterministic, so
`python3 ../tools/check_reference.py .` must report identical files.
