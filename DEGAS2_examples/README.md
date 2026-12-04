# DEGAS2 example cases (UEDGE coupling and vacuum neutral model)

Six ready-to-run cases for the Monte-Carlo neutral transport code DEGAS2 on a UEDGE
plasma solution, with stored reference results, a run script, plotting scripts and a
reference of the input options. DEGAS2 itself is **not** included: you need your own
DEGAS2 checkout (licensed separately). This folder only holds input files, data and
scripts.

**Contents**
1. [What is here](#1-what-is-here)
2. [Requirements: building DEGAS2 (Linux)](#2-requirements-building-degas2-linux)
3. [Running the examples](#3-running-the-examples)
4. [Looking at the results](#4-looking-at-the-results)
5. [Changing the inputs](#5-changing-the-inputs)
6. [Things worth knowing](#6-things-worth-knowing)
- [Appendix: reactions and PMI in `data/`](#appendix-reactions-and-pmi-in-data)

**Quick start** (details in sections 2–4):

```bash
sudo apt install build-essential gfortran cmake git libnetcdf-dev libnetcdff-dev libhdf5-dev netcdf-bin
pip install numpy h5py matplotlib scipy
cd DEGAS2_examples
tools/build_degas2.sh ~/codes/degas2_uedge uedge     # two checkouts of the DEGAS2 source
tools/build_degas2.sh ~/codes/degas2_default
export DEGAS2_BIN_UEDGE=~/codes/degas2_uedge/build/bin
export DEGAS2_BIN_DEFAULT=~/codes/degas2_default/build/bin
./run_examples.sh                                    # runs all cases, prints PASS/FAIL
python3 plotting/plot_case.py all                    # figures in <case>/figures/
```

---

## 1. What is here

### The cases

All cases use the same UEDGE solution: the single-null case `nomol_tg_lores` (54×31 grid,
deuterium plasma), stored in `uedgeInfo/uedata.u`.

| case | what it computes | DEGAS2 build | runtime |
|---|---|---|---|
| [`1_uedge_novacuum/`](1_uedge_novacuum/README.md) | Neutrals on the **UEDGE grid only**. Everything outside the grid is a recycling wall (R = 1), and the core boundary absorbs. This is the geometry UEDGE's fluid neutrals see, so it is the reference for kinetic-vs-fluid comparisons. | `uedge` | ~10 s |
| [`2_uedge_vacuum/`](2_uedge_vacuum/README.md) | Neutrals on the UEDGE grid **plus the vacuum regions** between the grid and the vessel wall (main SOL and private-flux region): the standard DEGAS2–UEDGE setup. | `uedge` | ~10 s |
| [`3_vnm/`](3_vnm/README.md) | **Vacuum neutral model (VNM)**, outer wall. Vacuum region only, no plasma. D atoms are launched from each of the 54 faces of the UEDGE outer boundary and followed until they re-enter the UEDGE domain. Result: the 54×54 tele-transport matrix that UEDGE's VNM uses as a boundary condition. | `default` | ~20 min (500k flights/source); ~15 s quick test |
| [`4_vnm_pfr/`](4_vnm_pfr/README.md) | VNM for the outer wall **and the private-flux region** (two separate vacuum regions, 78 sources): outer-wall (54×54) and PFR (24×24) matrices. | `default` | ~23 min; ~1 min quick test |
| [`5a_uedge_novacuum_wallrecyc/`](5a_uedge_novacuum_wallrecyc/README.md) | Case 1 **plus wall recycling**: the UEDGE ion flux through the outer and PFR boundaries is recycled as `plate` sources on those boundaries (one wall segment per UEDGE face, no mapping). | `uedge` | ~10 s |
| [`5b_uedge_vacuum_wallrecyc/`](5b_uedge_vacuum_wallrecyc/README.md) | Case 2 **plus wall recycling**: the same boundary fluxes, put on the real vessel and PF walls behind the vacuum region (each UEDGE face projected along the boundary normal). | `uedge` | ~10 s |

Cases 1, 2, 5a and 5b share all plasma and physics inputs. Cases 1 and 2 (and 5a and
5b) differ only in the geometry, so comparing them shows the effect of the vacuum
region; 5a and 5b add the wall-recycling sources to 1 and 2. The target-recycling and
recombination sources are the same in all four. Each case README describes its
geometry, sources and reference in detail.

### Folder layout

```
README.md            this file
run_examples.sh      run all (or one) of the cases and check them against the references
data/                atomic and PMI (wall-interaction) data, shared by all cases
uedgeInfo/           shared UEDGE input: uedata.u (UEDGE solution), vesselwall (wall file),
                     uedge_northbound_R/Z (nodes of the UEDGE outer boundary, used by 3_vnm),
                     uedge_wall_fluxes.txt (UEDGE ion flux through the outer and PFR
                     boundaries, used by 5a and 5b)
<case>/
  README.md          geometry, sources, results and reference of this case
  case.conf          which DEGAS2 build, which input files (read by tools/run_degas2.sh)
  degas2.in          file names used by all DEGAS2 executables (relative paths)
  input/             pr.input dg.in db.in rb.in tally.input + outputbrowser script
  scripts/           (VNM cases) input generation and matrix assembly
  reference/         reference tallies (and transport matrix)
tools/               run_degas2.sh, check_reference.py, clean.sh, build_degas2.sh,
                     set_nflights.py, list_options.py, uedge_wall_fluxes.py (needs UEDGE),
                     make_wall_sources.py (wall-recycling sources of 5a, 5b)
plotting/            plot_case.py (all figures of a case) and the scripts it calls:
                     plot_geometry.py, plot_density.py, plot_compare.py,
                     plot_wall_sources.py, plot_vnm_density.py, plot_vnm_matrix.py
pylib/degas2py/      Python readers for DEGAS2 output, used by the plots (see pylib/README.md)
templates/           pr.input_D_all_options: pr.input with every D / D2 reaction and PMI
example_figures/<case>/  DEGAS2 results of the showcase runs (figures shown in the READMEs)
```

A case directory only runs inside this folder, because it reads `../data/` and
`../uedgeInfo/`.

---

## 2. Requirements: building DEGAS2 (Linux)

Tested on Ubuntu 24.04 with gcc/gfortran 13.3, netCDF-C 4.9 / netCDF-Fortran 4.5,
HDF5 1.10, cmake 4.x and DEGAS2 from `github.com/gjwilkie/degas2`, commit `a235bb9`
(serial).

### 2.1 System packages and Python

```bash
sudo apt install build-essential gfortran cmake git \
                 libnetcdf-dev libnetcdff-dev libhdf5-dev netcdf-bin
pip install numpy h5py matplotlib scipy      # in a venv if you like
```
`netcdf-bin` provides `ncdump`, which is handy for looking at DEGAS2's netCDF files.
Python (3.8 or newer) is needed for the VNM input generation and matrix assembly
(`numpy`, `h5py`) and for the plots (`matplotlib`, and `scipy` or `netCDF4` to read
netCDF files).

### 2.2 Two DEGAS2 builds

`defineback` (the step that sets up the plasma background and the sources) gets its
plasma routine at **compile time**, so the cases need two builds of the same source:

| build | used by | how |
|---|---|---|
| `uedge` | `1_uedge_novacuum`, `2_uedge_vacuum` | `src/uedgeback.web` copied to `src/usr2dplasma.web`: `defineback` reads the UEDGE plasma file and creates the target-recycling sources from the UEDGE ion fluxes |
| `default` | `3_vnm`, `4_vnm_pfr` | no `src/usr2dplasma.web`: `defineback` uses the generic `def2dplasma` (plasma given zone by zone; here a dummy vacuum plasma) |

Use two separate checkouts:

```bash
mkdir -p ~/codes && cd ~/codes
git clone --recursive <degas2-repo-url> degas2_uedge      # e.g. gjwilkie/degas2
git clone --recursive <degas2-repo-url> degas2_default

cd /path/to/DEGAS2_examples
tools/build_degas2.sh ~/codes/degas2_uedge  uedge        # ~30 s each
tools/build_degas2.sh ~/codes/degas2_default
```

`tools/build_degas2.sh` does the following (in a clean environment, so that compilers
or libraries from other environments are not picked up):

```bash
cp src/uedgeback.web src/usr2dplasma.web; touch src/usr2dplasma.web   # uedge build only
mkdir -p build && cd build
cmake .. -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
         -DCMAKE_C_COMPILER=/usr/bin/gcc -DCMAKE_Fortran_COMPILER=/usr/bin/gfortran
make -j8 datasetup problemsetup definegeometry2d defineback tallysetup flighttest outputbrowser
```

The executables end up in `<checkout>/build/bin`. To switch an existing checkout to the
other build, remove `build/` and add or delete `src/usr2dplasma.web`, then rebuild.
MPI is not needed.

### 2.3 Tell the examples where the executables are

```bash
export DEGAS2_BIN_UEDGE=~/codes/degas2_uedge/build/bin
export DEGAS2_BIN_DEFAULT=~/codes/degas2_default/build/bin
```
Put these in `~/.bashrc` (or your venv's `activate`). `tools/run_degas2.sh` picks the
right one from `BUILD=` in each case's `case.conf`.

---

## 3. Running the examples

### 3.1 All cases at once

```bash
./run_examples.sh              # cases 1, 2, 5a, 5b (~10 s each), quick tests of 3 and 4
./run_examples.sh 2            # one case (1, 2, 3, 4, 5a or 5b)
./run_examples.sh 3 full       # VNM case at reference statistics (500k flights/source)
PYTHON=/path/to/python ./run_examples.sh     # python with numpy + h5py (default python3)
```
Each case is run and compared with its reference, ending in `PASS` or `FAIL`. The
quick VNM tests run 5000 flights per source and restore the 500k-flight inputs
afterwards.

### 3.2 One case with the run script

```bash
tools/run_degas2.sh 2_uedge_vacuum                 # all 7 steps
tools/run_degas2.sh 2_uedge_vacuum flighttest browse    # only some steps
python3 tools/check_reference.py 2_uedge_vacuum
tools/clean.sh 2_uedge_vacuum                      # remove everything a run created
```
For the VNM cases, generate the inputs first (and assemble the matrix afterwards):

```bash
python3 3_vnm/scripts/make_vnm_inputs.py --nflights 5000   # without option: 500k (reference)
tools/run_degas2.sh 3_vnm
(cd 3_vnm && python3 scripts/exit_matrix.py)              # -> output/transport_matrix.h5
python3 tools/check_reference.py 3_vnm
```

### 3.3 Number of flights (Monte-Carlo statistics)

The runs as shipped are **quick showcases**, not production runs:

| case | flights as run by `./run_examples.sh` | reference |
|---|---|---|
| 1, 2 | 100 per source group (2 targets + recombination) | same |
| 5a, 5b | 100 per source group (2 targets + 2 walls + recombination) | same |
| 3, 4 | 5000 per boundary face (`quick`) | 500 000 per face |

All figures in this README come from these quick runs, so their noise (e.g. speckled
densities far from the sources) is expected. For real results use many more flights;
the run time grows in proportion.

**Cases 1 and 2.** The target-recycling sources are made by `defineback` from the UEDGE
fluxes with a fixed 100 flights per group; `db.in` has no keyword for this. Raise the
number in `output/bk.nc` after the background step:

```bash
tools/run_degas2.sh 2_uedge_vacuum datasetup problemsetup geometry background
python3 tools/set_nflights.py 2_uedge_vacuum 10000     # all groups; --groups 1 2 for some
tools/run_degas2.sh 2_uedge_vacuum tallysetup flighttest browse
python3 plotting/plot_case.py 2_uedge_vacuum
```
(1000 flights per group take about 10 s; rerunning the background step resets the number
to 100. Sources added to `db.in` by hand take `source_nflights`.)

**Cases 5a and 5b.** The same for the target groups (1, 2) and recombination (5); the
wall groups (3, 4) are defined in `db.in` and take their number from it:

```bash
python3 tools/make_wall_sources.py 5b_uedge_vacuum_wallrecyc --nflights 10000  # needs output/dg.nc
tools/run_degas2.sh 5b_uedge_vacuum_wallrecyc background
python3 tools/set_nflights.py 5b_uedge_vacuum_wallrecyc 10000 --groups 1 2 5
tools/run_degas2.sh 5b_uedge_vacuum_wallrecyc tallysetup flighttest browse
```

**Cases 3 and 4.** The number is set in `input/db.in` by the input generator:

```bash
python3 3_vnm/scripts/make_vnm_inputs.py --nflights 50000
tools/run_degas2.sh 3_vnm
(cd 3_vnm && python3 scripts/exit_matrix.py)
python3 plotting/plot_case.py 3_vnm
python3 3_vnm/scripts/make_vnm_inputs.py               # back to the 500k reference inputs
```
`./run_examples.sh 3 full` runs the 500k reference (~20 min for case 3, ~23 min for 4).

### 3.4 The DEGAS2 steps, by hand

The same steps can be typed in, from inside a case directory:

```bash
cd 2_uedge_vacuum
B=$DEGAS2_BIN_UEDGE                     # $DEGAS2_BIN_DEFAULT for 3_vnm, 4_vnm_pfr
mkdir -p output tallies                 # DEGAS2 does not create directories
$B/datasetup
$B/problemsetup
$B/definegeometry2d input/dg.in
$B/defineback input/db.in
$B/tallysetup
$B/flighttest
$B/outputbrowser input/bscript_std < /dev/null     # 3_vnm, 4_vnm_pfr: input/opscript
python3 ../tools/check_reference.py .
```

| # | step | reads | writes |
|---|---|---|---|
| 1 | `datasetup` | `../data/*.input` (catalogs of elements, species, materials, reactions, PMI) | `../data/*.nc` index files |
| 2 | `problemsetup` | `input/pr.input` (species, reactions, materials, PMI) | `output/pr.nc` |
| 3 | `definegeometry2d input/dg.in` | `input/dg.in` + UEDGE mesh `../uedgeInfo/uedata.u` and/or a wall file | `output/dg.nc`, `output/polygons.nc`, `poly_*` (polygon outlines) |
| 4 | `defineback input/db.in` | `input/db.in` (sources) → `input/rb.in` (plasma) | `output/bk.nc` |
| 5 | `tallysetup` | `input/tally.input` (which quantities to score) | `output/tally.nc` |
| 6 | `flighttest` | all of the above | `output/degas2_output.nc`, plus text files `density.out`, `sources.out`, `testdata.out` |
| 7 | `outputbrowser <script>` | `output/degas2_output.nc` + the script | text tally files in `tallies/` |

All executables read `./degas2.in` in the current directory, which lists the file names
of steps 1, 2, 5 and 6 (`problemsetup` and `tallysetup` take no argument).
`tools/run_degas2.sh` also copies the inputs it used to `output/inputs_used/`.

### 3.5 The input files of a case

| file | what it sets | cases |
|---|---|---|
| `degas2.in` | file names of data catalogs, problem, geometry, background, tally and output files | all |
| `input/pr.input` | test species (D, D2, D2+), background species (e, D+), reactions, wall materials, PMI | all |
| `input/dg.in` | geometry: UEDGE mesh, wall file, polygons and their zone type (plasma, vacuum, solid, exit), wall material and recycling coefficient | all |
| `input/db.in` | sources. Cases 1, 2: only `plasma_file`, the target-recycling sources come from UEDGE. VNM cases: one D puff per boundary face | all |
| `input/rb.in` | plasma. Cases 1, 2: the UEDGE file and its ion species. VNM cases: a dummy plasma (1 eV, 1 m⁻³) | all |
| `input/tally.input` | which quantities are scored | all |
| `input/bscript_std`, `input/opscript` | `outputbrowser` script: which tallies to write to which file | 1, 2 / 3, 4 |
| `input/wall_+UEDGEboundary.txt` / `input/walls_vnm_pfr.txt`, `input/segments.txt` | wall file (vessel + UEDGE boundary) and the list source group → UEDGE cell ix of the emitting face, written by `scripts/make_vnm_inputs.py` | 3, 4 |

Section 5 lists the options in each of these files.

---

## 4. Looking at the results

### 4.1 Tally files

`outputbrowser` writes one text file per tally into `tallies/`. Line 2 is the tally
name, followed by a table and, at the end, the legend of the columns and rows.
Columns are the **problem species**:

| column | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| species | e | D+ | (placeholder) | D | D2 | D2+ |

Rows are zones (volume tallies), wall/target sectors (surface tallies) or reactions.
Each value comes with its relative Monte-Carlo standard deviation. All values are
for the **source strengths given in the inputs** (for cases 1 and 2, the UEDGE target
ion fluxes), so currents are in particles/s, densities in m⁻³, pressures in Pa.

Cases 1 and 2 (`input/bscript_std`):

| file | content |
|---|---|
| `current_incident_on_wall`, `current_emitted_from_wall` | particle current per wall/target sector and species |
| `total_current_incident_on_wall`, `total_current_emitted_from_wall` | the same, summed over all sectors |
| `energy_current_incident_on_wall`, `energy_current_emitted_from_wall` | energy current per sector |
| `wall_energy_spectrum_isp45`, `wall_angle_spectrum_isp45` | energy and angle spectra of D and D2 hitting the walls |
| `exit_current`, `total_exit_current` | current into exit zones (core boundary) |
| `neutral_density`, `neutral_pressure` | per zone and test species |
| `ion_source_rate` | ionization source (D+) per zone |
| `total_ion_source_rate`, `total_ion_source_rate_by_reaction` | volume-integrated sources and sinks, total and per reaction |
| `total_pv_current` (case 2 only) | current through the plasma–vacuum interface (diagnostic surface) |

VNM cases (`input/opscript`):

| file | content |
|---|---|
| `exit_group_<g>` | current of each species through each face of the UEDGE boundary, for source group g (one group per emitting face; `input/segments.txt` gives its UEDGE cell ix) |
| `neutral_density` | density per zone with all faces emitting at their source strength |
| `density_group_<g>` | density per zone for single emitting faces; which groups is set by `make_vnm_inputs.py --density-groups` (default: next to each target, top, outer midplane; case 4 also one PFR face per leg) |

The tally **numbers** depend on the geometry (a diagnostic surface in `dg.in` adds a
tally), which is why case 1 and case 2 have different `bscript_std` files. When writing
your own script, list the numbers with `ncdump -v tally_name output/tally.nc`.

### 4.2 Plots

One command makes all standard figures of a case (or of every case that has been run):

```bash
python3 plotting/plot_case.py all                 # or: plot_case.py 3_vnm
python3 plotting/plot_case.py all --format png,pdf --dpi 300
```
Figures go to `<case>/figures/` (`--outdir DIR` writes to `DIR/<case>/`):

| figure | cases | script | content |
|---|---|---|---|
| `geometry` | all | `plot_geometry.py` | (a) UEDGE mesh and walls, (b) polygons of `dg.in`, (c) cells in which DEGAS2 tracks neutrals |
| `density_D`, `density_D2` | 1, 2, 5a, 5b | `plot_density.py` | D atom / D2 molecule density |
| `compare_<other case>_D`, `_D2` | 1, 5a, 5b | `plot_compare.py` | two cases on the UEDGE grid: both densities and their ratio (1: vs 2; 5a: vs 1; 5b: vs 2 and vs 5a) |
| `wall_sources` | 5a, 5b | `plot_wall_sources.py` | UEDGE boundary faces and the wall segments their ion current is recycled on |
| `vnm_density_D` | 3, 4 | `plot_vnm_density.py` | D density in the vacuum, all faces emitting |
| `vnm_density_faces` | 3, 4 | `plot_vnm_density.py` | D density from single emitting faces (marked in magenta) |
| `vnm_matrix`, `vnm_rowsums`, `vnm_colsums` (+ `_pf`) | 3, 4 | `plot_vnm_matrix.py` | tele-transport matrix, returned fraction per source face, received fraction per face (case 4 also for the PFR) |

The scripts can be run on their own, with more options (`--help`), e.g.
`plot_geometry.py --panels mesh,cells`, `plot_density.py --species D --vmin 1e14`,
`plot_vnm_density.py --decades 3`, `plot_vnm_matrix.py --h5 3_vnm/reference/transport_matrix.h5`
(the 500k reference), `plot_compare.py <caseA> <caseB>`. Common options: `--show`,
`--format`, `--dpi`, `--outdir`.

The figures below come from the quick showcase runs (section 3.3) and are kept in
`example_figures/<case>/`; each case README shows all of its figures.

**Geometry** (`2_uedge_vacuum`):

![geometry of 2_uedge_vacuum](example_figures/2_uedge_vacuum/geometry.png)

**Neutral densities** (`2_uedge_vacuum`, D atoms and D2 molecules); the dashed line is the
UEDGE outer boundary:

<img src="example_figures/2_uedge_vacuum/density_D.png" width="300" alt="D density, 2_uedge_vacuum"> <img src="example_figures/2_uedge_vacuum/density_D2.png" width="300" alt="D2 density, 2_uedge_vacuum">

**With vs without vacuum region** (`plot_compare.py 1_uedge_novacuum 2_uedge_vacuum`). Near the
targets the two agree within the noise; with the vacuum region, atoms also reach the main
SOL through the vacuum (ratio > 10 on the outboard side):

![case 1 vs case 2](example_figures/1_uedge_novacuum/compare_2_uedge_vacuum_D.png)

**Wall-recycling sources** (`5b_uedge_vacuum_wallrecyc`). The UEDGE ion current through
the outer and PFR boundaries (thin, inner lines) and the vessel / PF wall segments it is
recycled on (thick, outer lines); grey lines show where each face lands on the wall:

![wall sources, 5b_uedge_vacuum_wallrecyc](example_figures/5b_uedge_vacuum_wallrecyc/wall_sources.png)

**VNM: density from single emitting faces** (`4_vnm_pfr`). Where the atoms launched from
one face of the UEDGE boundary (magenta) go before they re-enter the UEDGE domain:

![single-face densities, 4_vnm_pfr](example_figures/4_vnm_pfr/vnm_density_faces.png)

**VNM tele-transport matrix** (`3_vnm`). Element (i, j) is the fraction of atoms launched
from boundary face i that re-enter the UEDGE domain through face j. Index i is the face
of UEDGE poloidal cell ix = i + 1 on the outer boundary, from the inner to the outer
target. The row sums are 1 because the wall recycles everything and the UEDGE boundary
is the only sink.

<img src="example_figures/3_vnm/vnm_matrix.png" width="360" alt="VNM matrix, 3_vnm"> <img src="example_figures/3_vnm/vnm_rowsums.png" width="380" alt="VNM row sums, 3_vnm">

### 4.3 VNM matrix files

`scripts/exit_matrix.py` writes `output/transport_matrix.h5` (rows = source face,
columns = receiving face, normalised to the source strength):

| dataset | meaning |
|---|---|
| `Mat_D0` (= `Mat`) | returned as D atoms |
| `Mat_D2` | returned as D2 (counted as D atoms); zero with atom re-emission (`hdesorbc_atom`) |
| `Mat_Dtot` | total D returned = `Mat_D0` + 2 `Mat_D2`; this is what UEDGE's VNM reads |
| `Mat_pf_*` (case 4) | the same for the private-flux region (24×24) |

### 4.4 Checking against the references

`tools/check_reference.py <case>`:
- cases 1, 2, 5a, 5b: DEGAS2 has a fixed random seed, so with the same inputs and build
  every tally file must be **identical** to `reference/tallies/`;
- cases 3, 4: the matrix is compared element by element with the 500k-flight reference.
  The rms of the normalised difference (z) should be about 1 (pure Monte-Carlo noise).

### 4.5 Reading the output in Python

`pylib/degas2py` has readers for polygons, `density.out`, tally files and VNM matrices:

```python
import sys; sys.path.insert(0, 'pylib')
import degas2py as d2
t = d2.read_tally('2_uedge_vacuum/tallies/neutral_density')
nD = t.zone_values('D')                                   # D density per zone
cells = d2.read_polygons('2_uedge_vacuum/output/polygons.nc')
M = d2.vnm.read_h5('3_vnm/reference/transport_matrix.h5')
```
See [`pylib/README.md`](pylib/README.md) for the full list.

---

## 5. Changing the inputs

The cases use a fixed set of inputs. This section lists the alternatives in each input
file. Full descriptions are in the DEGAS2 manual (`Doc/degas2_all.pdf` in the DEGAS2
checkout).

| choice | file | keyword(s) |
|---|---|---|
| neutral (test) species, plasma (background) species | `input/pr.input` | `TEST`, `BACKGROUND` |
| atomic / molecular reactions (ionization, CX, recombination, elastic, D2 chain) | `input/pr.input` | `REACTION` |
| wall materials | `input/pr.input` + `input/dg.in` | `MATERIALS`; `material` per polygon |
| wall interaction: reflection, desorption (D → D2) | `input/pr.input` | `PMI` |
| **recycling coefficient**, wall temperature | `input/dg.in` | `recyc_coef R`, `temperature T[K]` per polygon |
| absorbing boundary (pump, core) | `input/dg.in` | `new_zone exit` or `recyc_coef 0` |
| sources: plate recycling, gas puff, volume source | `input/db.in` | `new_source_group` ... |
| plasma background (UEDGE) and plasma in vacuum regions | `input/rb.in` | `uedge_file`, `ion_species`, `bdy_*` |
| output quantities | `input/tally.input`, outputbrowser script | tally numbers |

### 5.1 `pr.input`: species, reactions, materials, PMI

**Start from [`templates/pr.input_D_all_options`](templates/pr.input_D_all_options).**
It contains every deuterium-relevant reaction and PMI with a one-line explanation.
With its defaults active it reproduces `2_uedge_vacuum` exactly.

How the cases compare:

| | cases 1, 2 | cases 3, 4 (VNM) |
|---|---|---|
| test species | D, D2, D2+ | D, D2, D2+ (only D launched) |
| reactions | ionization, CX (`dd_chargex`), recombination, D+–D and D+–D2 elastic, full D2/D2+ chain (8 reactions) | ionization, CX, recombination only (the plasma is a 1 eV, 1 m⁻³ dummy, so in practice none act) |
| PMI | `dreflc hdesorbc h2desorbc`: D reflected (Ruzic data) or desorbed as D2, D2 desorbed | `hdesorbc_atom`: D re-emitted thermally as a D **atom**, no reflection |

So cases 1 and 2 use the **standard full D + D2 model**. They leave out only
neutral-neutral collisions (BGK, which needs iterative runs) and data alternatives.
The VNM cases are deliberately **minimal**: they only follow atoms through the vacuum
geometry.

Format rules (`problemsetup` crashes or hangs without a message otherwise):
- The first non-comment line is a header (`$Id ...`) that is skipped. If it is missing,
  `problemsetup` loops forever.
- Comments must be on their **own line**. A trailing `# comment` after a name segfaults.
- A name that is not in `data/reactions.input` / `data/pmi.input` also segfaults.
- Do not combine alternatives for the same process (e.g. `dd_chargex` + `hchex`).
- The order of reactions changes the random sequence (results within MC noise), not the
  physics.

List what `data/` provides (the full lists are in the [appendix](#appendix-reactions-and-pmi-in-data)):
```bash
python3 tools/list_options.py .               # all reactions + PMI
python3 tools/list_options.py . --grep mo     # e.g. only molybdenum
```

#### How recycling and PMI work together

When a D atom (or a recycling D⁺ ion at a target) hits a wall sector of a polygon
with `recyc_coef R`:

```
P_reflect = from the reflection PMI (e.g. dreflc; depends on energy and angle) -> fast D
P_desorb  = R - P_reflect   from the desorption PMI (e.g. hdesorbc) -> thermal, at the
                            polygon "temperature"; D2 for the standard models
P_absorb  = 1 - R           (pumped)
```
D2 hitting a wall is handled by its own PMI (`h2desorbc`). `R = 0` is an absorbing wall;
`new_zone exit` is also absorbing, but there flights end without selecting a PMI.

### 5.2 `dg.in`: geometry, walls, recycling

Per polygon (each property applies to all following polygons until it is set again):

| keyword | meaning |
|---|---|
| `new_zone plasma \| vacuum \| solid \| exit` | type of the following polygons. `exit` = absorbing (core boundary, pumps) |
| `stratum n` | label; used by sources (`source_stratum`), `bdy_*` in `rb.in`, and tallies |
| `material C` | wall material (must be in `MATERIALS` of `pr.input`) |
| `recyc_coef R` | recycling coefficient, 0 ≤ R ≤ 1 (default 1) |
| `temperature T` | wall temperature in **K**, sets the energy of desorbed particles |
| `uedge_mesh file`, `edge ix1 ix2 iy1 iy2 [xcut] [reverse]`, `wall n i1 i2 [reverse]`, `outer ...` | polygon pieces from the UEDGE mesh / wall file / bounding box |
| `triangulate_to_zones`, `triangulate_polygon`, `triangle_area A` | meshing |
| `new_diagnostic`, `aux_stratum` | diagnostic surfaces (add tallies and **shift the tally numbers**) |

Examples: a pumped divertor surface `recyc_coef 0.98`; a 300 K wall `temperature 300.`.
Cases 1 and 2 show the two ways of closing the geometry around a UEDGE mesh: solid
polygons directly on the mesh boundary (case 1) or vacuum polygons out to a vessel wall
file (case 2).

### 5.3 `db.in`: sources

With the `uedge` build, `plasma_file <rb.in>` creates the **plate recycling sources**
automatically, one group per ion species per target, from the UEDGE target fluxes
(100 flights per group). Further groups must come **after** `plasma_file`:

```
plasma_file ./input/rb.in
new_source_group
  source_type puff
  source_geom surface
  source_species D2
  source_root_sp D2
  source_stratum 3
  source_segment *
  specify_current
  source_strength 1.e20
  source_nflights 10000
end_source_group
```

| keyword | meaning |
|---|---|
| `source_type` | `puff`, `plate` (recycling ions), `vol_source` (zone list in a `source_file`), `plt_e_bins` |
| `source_geom` | `surface` or `volume` (required, no default) |
| `source_species` / `source_root_sp` | launched test species / underlying species (same for a puff; the ion for `plate`) |
| `source_stratum`, `source_segment` | where: stratum from `dg.in` and its segment(s); `*` = all |
| `specify_current` / `specify_flux` | strength in particles/s / in particles m⁻² s⁻¹ (`specify_flux` is the default) |
| `source_strength` | the strength |
| `source_nflights` | Monte-Carlo flights for this group (default 100) |
| `source_puff_temp`, `source_puff_exponent` | puff temperature in **K** (default 300), cosⁿ angular distribution (default n = 1) |
| `source_file` | per-segment strengths (or `vol_source` zones) from a file |

`3_vnm/input/db.in` is a working example with 54 surface puffs (one per face).
`recomb` sources are added automatically when `hrecombine` is in `pr.input`.

**Wall recycling of the UEDGE boundary flux** (cases 5a, 5b). `uedata.u` holds only the
target fluxes, so the ion flux through the outer and PFR boundaries is taken from the
UEDGE solution and added as `plate` source groups (strength = incident ion current) in
two steps:

```bash
python3 tools/uedge_wall_fluxes.py <uedge case dir>     # needs UEDGE + uetools; writes
                                                        # uedgeInfo/uedge_wall_fluxes.txt
tools/run_degas2.sh <case> datasetup problemsetup geometry
python3 tools/make_wall_sources.py <case>               # input/wall_source_*.in, db.in
```
`make_wall_sources.py` finds the wall segments behind each UEDGE boundary in
`output/dg.nc` and moves each face onto them along the boundary normal (no change when
the wall is the UEDGE boundary, as in 5a). The source files use the `row` format:
`stratum`, `segment`, `F` (current), and `T(1)` = Te, `T(2)` = Ti (eV), `V_PAR` (m/s) of
the UEDGE boundary cells, from which defineback computes the sheath energy of the
incident ions. A `plate` source needs a material surface: the transparent UEDGE
boundary of case 2 cannot carry one (`defineback` drops such a group with 0 segments).

### 5.4 `rb.in` (uedge build): plasma

| keyword | meaning |
|---|---|
| `uedge_file f` | UEDGE file written by `bbb.writemcnfile` |
| `ion_species D+ C+ ...` | species in the UEDGE file, **in UEDGE order** |
| `polygon_file ./output/polygons.nc` | needed for `bdy_*` |
| `bdy_ni sp stratum n`, `bdy_te stratum Te`, `bdy_ti stratum Ti`, `bdy_vr/bdy_vphi/bdy_vz sp stratum v` | assign plasma to the zones of a **vacuum-region** stratum from `dg.in` |

To run on another UEDGE solution, write its `uedata.u` with `bbb.writemcnfile` and
adapt the mesh indices in `dg.in` (`edge ...`) to the new grid.

### 5.5 Tallies

`input/tally.input` selects the tallies. `outputbrowser <script>` writes them to text
files **by number** (see 4.1 for how to find the numbers of your geometry).

---

## 6. Things worth knowing

- **Run from inside a case directory** (the run script does). All paths in the inputs,
  including those inside `data/pmi.input` and `data/reactions.input`, are relative to
  a case directory (`../data/...`, `./input/...`).
- `datasetup` rewrites the index files `data/{elements,species,materials,reactions,pmi}.nc`
  in the shared `data/`. They are the same for every case, but don't run two cases at
  the same time from the same folder.
- `data/` merges two DEGAS2 data snapshots. `hdesorbc` is `H + C -> H + H2` (cases 1
  and 2; older DEGAS2 data sets had `H + C -> H2`); the atom-only variant used by the
  VNM cases is `hdesorbc_atom`.
- DEGAS2 uses a fixed random seed: identical inputs and build give bit-identical
  results, and a change in the order of reactions or sources changes the random sequence.
- `outputbrowser` waits for a y/n answer after the script; run it with `< /dev/null`.
- Monte-Carlo noise: every tally value comes with its relative standard deviation. The
  shipped runs are quick showcases (100 flights per target source in cases 1 and 2,
  5000 per face in the VNM quick runs); see section 3.3 for more flights.

---

## Appendix: reactions and PMI in `data/`

Generated with `python3 tools/list_options.py . --markdown`. "data" tells whether the
data file is present in `data/`.

### Reactions (reactions.input, 53 entries)

| name | equation | type | description | data |
|---|---|---|---|---|
| `hionize` | `e + H * -> e + H+ + e` | ionize_suppress | electron impact ionization of hydrogen | yes |
| `hrecombine` | `e + H+ -> H *` | recombination | electron recombination of hydrogen | yes |
| `hionize5` | `e + H * -> e + H+ + e` | ionize_suppress | electron impact ionization of hydrogen J-R | yes |
| `hrecombine5` | `e + H+ -> H *` | recombination | electron recombination of hydrogen J-R | yes |
| `hchex` | `H+ + H -> H + H+` | chargex | hydrogen charge exchange | yes |
| `hchex_const` | `H+ + H => H + H+` | ion_conv | hydrogen charge exchange with const collision kernel | yes |
| `dchex_const` | `D+ + D => D + D+` | ion_conv | deuterium charge exchange with const collision kernel | yes |
| `dd_neut` | `D + D -> D + D` | bgk_elastic | deuterium deuterium elastic scattering | yes |
| `d2d2_neut` | `D2 + D2 -> D2 + D2` | bgk_elastic | molecular deuterium - molecular deuterium elastic scattering | yes |
| `dd2_neut` | `D + D2 -> D + D2` | bgk_elastic | deuterium - molecular deuterium elastic scattering | yes |
| `d2d_neut` | `D2 + D -> D2 + D` | bgk_elastic | molecular deuterium - deuterium elastic scattering | yes |
| `h2dis` | `e + H2 -> e + H + H` | dissoc | molecular hydrogen dissociation | yes |
| `h2dis_n3` | `e + H2 -> e + H + H *` | dissoc | molecular hydrogen dissociation to n=3 | yes |
| `h2ion` | `e + H2 -> e + H2+ + e` | ionize | molecular hydrogen ionization | yes |
| `h2dision` | `e + H2 -> e + H+ + H + e` | dissoc | molecular hydrogen dissociative ionization | yes |
| `h2pdis` | `e + H2+ -> e + H+ + H` | dissoc | molecular hydrogen ion dissociation | yes |
| `h2pdis_n3` | `e + H2+ -> e + H+ + H *` | dissoc | molecular hydrogen ion dissociation to n=3 | yes |
| `h2pdision` | `e + H2+ -> e + H+ + H+ + e` | dissoc | molecular hydrogen ion dissociative ionization | yes |
| `h2pdisrec` | `e + H2+ -> H + H *` | dissoc_rec | molecular hydrogen ion dissociative recombination | yes |
| `heioncramd` | `e + H -> e + H+ + e` | ionize_suppress | electron impact ionization of hydrogen CRAMD | yes |
| `hiioncramd` | `H+ + H -> H+ + H + e` | ionize_suppress | ion impact ionization of hydrogen CRAMD | yes |
| `herecramd` | `e + H+ -> H` | recombination | electron recombination of hydrogen CRAMD | yes |
| `h2discramd` | `e + H2 -> e + H * + H+ + e` | dissoc_cramd | molecular hydrogen dissociation with MAR CRAMD | yes |
| `dd_00_elastic` | `D+ + D => D+ + D` | elastic | atomic deuterium ion elastic scattering | yes |
| `dd_05_elastic` | `D+ + D => D+ + D` | elastic | atomic deuterium ion elastic scattering 5 Degree Cut-off | yes |
| `dd_chargex` | `D+ + D => D + D+` | chargex | deuterium charge exchange - Krstic data | yes |
| `dd2_00_elastic` | `D+ + D2 => D+ + D2` | elastic | molecular deuterium ion elastic scattering | yes |
| `dd2_05_elastic` | `D+ + D2 => D+ + D2` | elastic | molecular deuterium ion elastic scattering 5 Degree Cut-off | yes |
| `hh_00_elastic` | `H+ + H => H+ + H` | elastic | atomic hydrogen ion elastic scattering | yes |
| `hh_05_elastic` | `H+ + H => H+ + H` | elastic | atomic hydrogen ion elastic scattering 5 Degree Cut-off | yes |
| `hh_chargex` | `H+ + H => H + H+` | chargex | hydrogen charge exchange - Krstic data | yes |
| `hh2_00_elastic` | `H+ + H2 => H+ + H2` | elastic | molecular hydrogen ion elastic scattering | yes |
| `hh2_05_elastic` | `H+ + H2 => H+ + H2` | elastic | molecular hydrogen ion elastic scattering 5 Degree Cut-off | yes |
| `arionize` | `e + Ar -> e + Ar+ + e` | ionize_suppress | electron impact ionization of argon | yes |
| `archex` | `Ar+ + Ar -> Ar + Ar+` | chargex | argon charge exchange | yes |
| `heionizeII` | `e + He * -> e + He+ + e` | ionize_suppress | electron impact ionization of helium form II | yes |
| `herecombineII` | `e + He+ -> He *` | recombination | electron recombination of helium form II | yes |
| `heionizeI` | `e + He * -> e + He+ + e` | ionize_suppress | electron impact ionization of ground state helium form I | yes |
| `heexcite2_1` | `e + He * -> e + He(2|1S)` | excitation | electron impact excitation of ground state helium to (2|1S) form I | yes |
| `heexcite2_3` | `e + He * -> e + He(2|3S)` | excitation | electron impact excitation of ground state helium to (2|3S) form I | yes |
| `he2_1deexcite` | `e + He(2|1S) * -> e + He` | deexcitation | electron impact deexcitation of helium (2|1S) to ground state form I | yes |
| `he2_1ionize` | `e + He(2|1S) * -> e + He+ + e` | ionize_suppress | electron impact ionization of helium (2|1S) form I | yes |
| `he2_1deexcite2_3` | `e + He(2|1S) * -> e + He(2|3S)` | deexcitation | electron impact deexcitation of helium (2|1S) to (2|3S) form I | yes |
| `he2_3deexcite` | `e + He(2|3S) * -> e + He` | deexcitation | electron impact deexcitation of helium (2|3S) to ground state form I | yes |
| `he2_3excite2_1` | `e + He(2|3S) * -> e + He(2|1S)` | excitation | electron impact excitation of helium (2|3S) to (2|1S) form I | yes |
| `he2_3ionize` | `e + He(2|3S) * -> e + He+ + e` | ionize_suppress | electron impact ionization of helium (2|3S) form I | yes |
| `herecombineI` | `e + He+ -> He *` | recombination | electron recombination of helium form I | yes |
| `he2_1recombine` | `e + He+ -> He(2|1S) *` | recombination | electron recombination of helium to (2|1S) form I | yes |
| `he2_3recombine` | `e + He+ -> He(2|3S) *` | recombination | electron recombination of helium to (2|3S) form I | yes |
| `dhe_00_elastic` | `D+ + He => D+ + He` | elastic | helium deuterium ion elastic scattering | yes |
| `dhe_05_elastic` | `D+ + He => D+ + He` | elastic | helium deuterium ion elastic scattering 5 Degree Cut-off | yes |
| `he2chex` | `He+2 + He -> He + He+2` | chargex | helium double charge exchange | yes |
| `lihe_00_elastic` | `He + Li => He + Li` | elastic | lithium helium elastic scattering constant cross section | yes |

### PMI (pmi.input, 55 entries)

| name | equation | type | description | data |
|---|---|---|---|---|
| `hreflc` | `H + C => H` | reflection | hydrogen reflection (ruzic) on carbon | yes |
| `dreflc` | `D + C => D` | reflection | deuterium reflection (ruzic) on carbon | yes |
| `treflc` | `T + C => T` | reflection | tritium reflection (ruzic) on carbon | yes |
| `hreflfe` | `H + Fe => H` | reflection | hydrogen reflection (marlowe) on iron | yes |
| `hereflfe` | `He + Fe => He` | reflection | helium reflection (marlowe) on iron | yes |
| `hreflmo` | `H + mo => H` | reflection | hydrogen reflection (ruzic) on molybdenum | yes |
| `dreflmo` | `D + mo => D` | reflection | deuterium reflection (ruzic) on molybdenum | yes |
| `D_refl_strim_Mo` | `D + mo => D` | reflection | deuterium reflection (trim) on molybdenum | yes |
| `D_refl_trim_Fe` | `D + Fe => D` | reflection | deuterium reflection (trim) on iron | yes |
| `hmirror` | `H + mirror -> H` | reflection | hydrogen reflection on mirror | yes |
| `diffuse_uniform` | `H + diffmirr -> H` | reflection | hydrogen diffuse reflection at uniform velocity angle | **missing** |
| `h2mirror` | `H2 + mirror -> H2` | reflection | hydrogen molecule reflection on mirror | yes |
| `hdesorbc` | `H + C -> H + H2` | desorption | hydrogen desorption from carbon | yes |
| `h2desorbc` | `H2 + C -> H2` | desorption | hydrogen molecule desorption from carbon | yes |
| `hdesorbmo` | `H + mo -> H2` | desorption | hydrogen desorption from molybdenum | yes |
| `hdesorbLi` | `H + Li -> H` | desorption | hydrogen desorption from lithium | yes |
| `h_des_maxw_mo` | `H + mo -> H2` | desorption | hydrogen desorption (with Maxwell flux distribution) from molybdenum | yes |
| `h_des_maxw_fe` | `H + Fe -> H2` | desorption | hydrogen desorption (with Maxwell flux distribution) from iron | yes |
| `h2desorbmo` | `H2 + mo -> H2` | desorption | hydrogen molecule desorption from molybdenum | yes |
| `h2_des_maxw_mo` | `H2 + mo -> H2` | desorption | hydrogen molecule desorption (with Maxwell flux distribution) from molybdenum | yes |
| `h2_des_maxw_fe` | `H2 + Fe -> H2` | desorption | hydrogen molecule desorption (with Maxwell flux distribution) from iron | yes |
| `arreflfe` | `Ar + Fe => Ar` | reflection | argon reflection on iron | yes |
| `ardesorbfe` | `Ar + Fe => Ar` | desorption | argon desorption from iron | yes |
| `armirror` | `Ar + mirror -> Ar` | reflection | argon reflection on mirror | yes |
| `He_refl_trim_C` | `He + C => He` | reflection | helium reflection (trim) on carbon | yes |
| `He_refl_trim_Fe` | `He + Fe => He` | reflection | helium reflection (trim) on iron | yes |
| `hedesorbc` | `He + C => He` | desorption | helium desorption from carbon | yes |
| `hemirror` | `He + mirror -> He` | reflection | helium reflection on mirror | yes |
| `He2_1_refl_trim_C` | `He(2|1S) + C => He` | reflection | helium (2|1S) reflection (trim) on carbon | yes |
| `He2_1_refl_trim_Fe` | `He(2|1S) + Fe => He` | reflection | helium (2|1S) reflection (trim) on iron | yes |
| `he2_1desorbc` | `He(2|1S) + C => He` | desorption | helium (2|1S) desorption from carbon | yes |
| `he2_1mirror` | `He(2|1S) + mirror -> He(2|1S)` | reflection | helium (2|1S) reflection on mirror | yes |
| `He2_3_refl_trim_C` | `He(2|3S) + C => He` | reflection | helium (2|3S) reflection (trim) on carbon | yes |
| `He2_3_refl_trim_Fe` | `He(2|3S) + Fe => He` | reflection | helium (2|3S) reflection (trim) on iron | yes |
| `he2_3desorbc` | `He(2|3S) + C => He` | desorption | helium (2|3S) desorption from carbon | yes |
| `he2_3mirror` | `He(2|3S) + mirror -> He(2|3S)` | reflection | helium (2|3S) reflection on mirror | yes |
| `dreflfe` | `D + Fe => D` | reflection | deuterium reflection (marlowe) on iron | yes |
| `H_refl_trim_Fe` | `H + Fe => H` | reflection | hydrogen reflection (trim) on iron | yes |
| `D_refl_vftrim_Li` | `D + Li => D` | reflection | D reflection on Li, VFTRIM data from Ruzic | yes |
| `H_refl_svftrim_Li` | `H + Li => H` | reflection | H reflection on Li, VFTRIM data from Ruzic | yes |
| `H_refl_reaxff_Li` | `H + Li => H` | reflection | H reflection on Li, data from Krstic | yes |
| `h2_des_maxw_Li` | `H2 + Li -> H2` | desorption | H2 desorption (with Maxwell flux distribution) from Li | yes |
| `D_refl_vftrim_LiOH` | `D + LiOH => D` | reflection | D reflection on LiOH, VFTRIM data from Ruzic | yes |
| `H_refl_vftrim_LiOH` | `H + LiOH => H` | reflection | H reflection on LiOH, VFTRIM data from Ruzic, copied from D | **missing** |
| `h_des_maxw_LiOH` | `H + LiOH -> H2` | desorption | H desorption (Maxwell flux) from LiOH | yes |
| `h2_des_maxw_LiOH` | `H2 + LiOH -> H2` | desorption | H2 desorption (Maxwell flux) from LiOH | yes |
| `D_refl_vftrim_TiC` | `D + TiC => D` | reflection | D reflection on TiC, VFTRIM data from Ruzic | yes |
| `h_des_maxw_TiC` | `H + TiC -> H2` | desorption | H desorption (Maxwell flux) from TiC | yes |
| `h2_des_maxw_TiC` | `H2 + TiC -> H2` | desorption | H2 desorption (Maxwell flux) from TiC | yes |
| `Li_adsorb_C` | `Li + C ->` | adsorption | lithium adsorption on carbon | yes |
| `Li_refl_C` | `Li + C -> Li` | reflection | lithium reflection on carbon | yes |
| `Li_des_maxw_Y2O3` | `Li + Y2O3 -> Li` | desorption | lithium desorption (Maxwell flux) from Y2O3 | yes |
| `hdesorbc_h2` | `H + C -> H2` | desorption | model for purely molecular desorption | **missing** |
| `hdesorbc_xgc` | `H + C -> H` | desorption | hydrogen molecular desorption hack for xgc | yes |
| `hdesorbc_atom` | `H + C -> H` | desorption | hydrogen desorption hack (atoms only; used by 3_vnm and 4_vnm_pfr) | yes |
