# Using MIDAS

This document describes how to configure and run MIDAS to compute electromagnetic scattering by complex-shaped particles.

---

## Directory Structure

MIDAS expects all input files to reside in an `inputs/` subdirectory relative to the working directory from which the executable is launched:

```
run_directory/
├── inputs/
│   ├── Simulation_data.dat       ← required: main configuration
│   ├── shape.dat  (or Cells.dat) ← required: particle geometry
│   ├── diel/                     ← refractive index files (.m files, table, or composition file)
│   └── SimShapes.dat             ← required only for batch shape runs
```

Output is written to a subfolder whose name is derived from the scatterer identity and size (e.g., `Results/p0004-ap=0.4mm`).

---

## Input Files

### 1. `Simulation_data.dat` — Main Configuration

This is the primary input file read by `Get_InputData`. The sections below follow the exact reading order of the code.

The file is read line by line, in a fixed order. Section titles (`** ... **`), blank lines and the label line before each value (e.g. `FarFieldApp =`) are skipped, but they must be there. The easiest way to write a new file is to start from one of the [`examples/`](../examples/) and change the values.

#### EM Wave Parameters

Specify either **frequency** or **wavelength**: a label line starting with `NFreq` selects frequencies; any other label (e.g. `NWavel`) selects wavelengths.

**Frequency mode (`NFreq`):**
```
NFreq  =
<number of frequencies>
minmax  (or: list)
Freqs (GHz) =                ! unit read at columns 8-10: MHz | GHz | THz
<freq_min> <freq_max>        (if minmax)
<f1> <f2> ... <fN>           (if list: all the values on one line)
```

**Wavelength mode (e.g. `NWavel`):**
```
NWavel =
<number of wavelengths>
minmax  (or: list)
Wavel (mm) =                 ! unit read at columns 8-9: m | mm | um
<wave_min>
<wave_max>                   (if minmax: two lines)
<w1> <w2> ... <wN>           (if list: all the values on one line)
```

Values can have any width (`13.6`, `013.600`, `1.4e3`). On one line, they can be separated by blanks, `,`, `;` or tabs, and `fmin-fmax` also works. If a value line in the frequency mode, or a list line in the wavelength mode, cannot be read or has fewer values than announced, MIDAS stops with an error that shows the line.

Unit mapping: `MHz ↔ m`, `GHz ↔ mm`, `THz ↔ um`.

---

#### Scatterer Geometry

```
<shape_list>      ! 0 = single shape; 1 = batch from SimShapes.dat; 2 = batch with suffix
<Outfld_name>     ! name of the root output folder

<type_s><info_s> [cells]   ! no space between type_s and info_s, e.g. 2p-0004, or 1 for a sphere
! type_s values:
!   1 = sphere 
!   2 = complex shape read from shape.dat
!   3 = cylinder 

<ap>              ! effective radius (in mm if GHz, um if THz, m if MHz)
                  ! for cylinders: <ac> <lc>  (radius and length)
```

---

#### Dielectric Properties

```
<dielcomp_option>  <Ndiel>
```

| `dielcomp_option` | Description | Additional lines |
|---|---|---|
| `fromonlymfile` | Single homogeneous material; one `.m` file | 1 filename |
| `fromshapefile` | Each cell's material index is read from shape.dat | `Ndiel` filenames |
| `fromdielcompositionfile` | Per-cell refractive index from `inputs/dielcomposition.dat` | none |
| `fromdieltable` | Dielectric table from `inputs/dielectric_table.txt` | none |

> **Note:** `fromdielcompositionfile`, `fromshapefile`, and `fromdieltable` require `type_s = 2`.

**`.m` file format** (3 header lines, then data):
```
<header line 1>
<header line 2>
<header line 3>
<lambda_um>  <m_real>  <m_imag>
...
```
The first column is the wavelength in **µm**, whatever the frequency unit of the simulation. Extra columns after `m_imag` (e.g. `eps1 eps2`) are ignored.

- **Any number of rows.** For each simulation frequency, MIDAS takes the row with the closest frequency, using the wavelength column. The file can have more rows than the run's frequencies (e.g. a full dispersion table), fewer rows, or the same number, in any order.
- **Single row.** A file with one data row is used for all the frequencies. Its wavelength is not used.
- **Warning.** If the closest row is more than 5 % away in frequency from a simulation frequency, MIDAS prints a warning and continues. Check the wavelength column of that file: it must hold the real wavelengths, not placeholder values.

This applies to the m-file options `fromonlymfile` and `fromshapefile`.

> **Note:** the options `random1` and `random2` are read from the input file but are still under development: the run stops with a message when it reaches them.

**`dielectric_table.txt` format:**
- First line: header containing `eps` (permittivity) or `m` (refractive index) label.
- Subsequent lines: one row per material, columns are `index  mr1 mi1  mr2 mi2 ...` for each frequency.
- If the header contains `eps`, the code automatically converts to refractive index.

**`dielcomposition.dat` format:**
```
<header>
Ndiel = <Ndiel> ; Nfreq = <Nfreq_dielfile>
<header>
<cell_id>  mr1 mi1  mr2 mi2  ...   (one row per cell)
```
The data rows are read with a **fixed format**: the cell id in 8 characters (`i8`), then each value in 9 characters with 4 decimals (`f9.4`). The columns are used **in order**: pair *n* goes to the run's *n*-th frequency, and extra pairs are ignored (no frequency matching). With `Nfreq_dielfile = 1`, the single pair is used for all the frequencies; any other `Nfreq_dielfile` smaller than `Nfreq` stops the run. The file must have at least as many rows as there are cells.

---

#### Discretization

```
Sc (um/m) =   ! label: must start with S
<Sc>          ! cell size (generally noted d) in um (THz/GHz) or m (MHz)
```

This cell size is used only when `type_s` ≠ 2. When `type_s = 2`, the cell size `d` (`Sc`) is instead derived from the effective radius `ap` by matching the total volume of the `N` discretization cells to that of the volume-equivalent sphere:

$$N\,d^3 = \frac{4}{3}\pi\,a_p^3 \quad\Longrightarrow\quad d = a_p\left(\frac{4\pi}{3N}\right)^{1/3}$$

The geometry is discretized once at the highest requested frequency.

---

#### Numerical Methods

```
<Nber_methods>
<method_1>
<method_2>
...
```

Available method names:

| Name | Description |
|---|---|
| `CBFM-E` | Characteristic Basis Function Method|
| `MoM` | Method of Moments (full matrix) |

---

#### Transmitters and Receivers

```
<NumIntType_t> / <NumIntType_r>   ! incident / scattering direction distribution
<Ninc_sugg>                       ! suggested number of incident directions
<Nscat_sugg>                      ! suggested number of scattering directions

! Transmitters (incident directions):
<theta_min>  <theta_max>  <NTrTheta>
<phi_min>    <phi_max>    <NTrPhi>

! Receivers (scattering directions):
<theta_min>  <theta_max>  <NRxTheta>
<phi_min>    <phi_max>    <NRxPhi>
<NPolBeta>

<wr_Sij>    ! 1 = write scattering matrices to S_files/
<wr_Qij>    ! 1 = write Q (efficiency) files to Q_files/
```

Direction distribution types (`NumIntType_t` for transmitters, `NumIntType_r` for receivers — both use the same codes):

| Code | Type | Angular averaging used |
|---|---|---|
| `un` | Uniform step in theta and phi | Adaptive quadrature over the uniform grid |
| `sd` | Spherical T-design | Equal-weight sum over design points |
| `lb` | Lebedev quadrature | Lebedev weights |
| `rf` | Custom directions read from `inputs/IncScattDirs.dat` | — |

> If `NTr = 1`, both `wr_Sij` and `wr_Qij` are automatically set to 1.

---

#### CBFM Parameters

```
<div_type>       ! block division strategy: SPH | CSH
<Navg_cells>     ! target average number of cells per block

<NiwsType>       ! incident waves for CBF generation: type (pl | sp | sh) + distribution (un | sd | lb), e.g. "pl lb", "sp sd"
<Niws>           ! number of incident waves for CBF generation
```

Block division strategies (`div_type`):

| Code | Strategy |
|---|---|
| `SPH` | Hierarchical octree subdivision — intended for sphere/Chebyshev-like compact shapes |
| `CSH` | Geometry-driven adaptive division along the principal axes — intended for complex/arbitrary shapes |

`NiwsType` sets the incident waves used to **generate the CBFs** of each block. The scattering problem itself is always solved for incident plane waves. It combines two codes on one line, in either order, with or without a separator (`pl lb`, `sp_sd`, `shun`), in lower or upper case:

| Code | Meaning |
|---|---|
| `pl` | Plane waves (default when no type is given) |
| `sp` | Spherical waves from point sources placed around each block centre, at 10 block radii (at least 10 wavelengths) |
| `sh` | Spherical harmonics. **Not implemented yet:** MIDAS prints a warning and uses `sp`. |
| `un` | Directions uniform in cos θ and φ (default when no distribution is given) |
| `sd` | Spherical T-design |
| `lb` | Lebedev quadrature |

An older input that gives only the distribution (e.g. `sd`) still works and means plane waves with that distribution.

`Niws` is a *suggested* count: MIDAS selects the closest available design or quadrature order. Automatic tuning of `Niws` from the block size and dielectric contrast (`set_Niws ≠ 0`) is currently disabled: `set_Niws` is fixed to 0 when the input is read.

---

#### Far-Field / Near-Field Mode

```
<CextIntFields>  ! 0 or 1 — store extinction cross section from internal field
<FFA>            ! 0 = near-field (writes Ei/Es); 1 = far-field (writes S and Q)
<Rso>            ! observation distance
```

---

#### Save Options

```
<verbose>          ! verbosity level
<save_Zc>          ! 1 = save impedance matrix to Sol_files/
<save_Eint>        ! 1 = save internal electric field to Sol_files/
<save_Eint_Nmax>   ! maximum Nbc for which Eint is saved (memory guard)
<save_Einc>        ! 1 = save incident field (useful for inversion algorithms)
```

---

### 2. Geometry Files

#### `shape.dat` (for `type_s = 2`)

`shape.dat` follows the **DDSCAT** dipole-lattice convention and is read by `Read_ShapeFile`. Both the number of header lines and the number of data columns are auto-detected by `Inspect_ShapeFile`, so no format flag is needed:

- Any line that contains a letter, or is blank, is treated as a **header** line.
- The **column count** is inferred from the first purely numeric line.

**Reading order:**

1. **Line 1** — free-text comment (ignored).
2. **Line 2** — the total number of cells; a trailing label after the count (e.g. `= NAT`) is allowed and ignored.
3. **Any remaining header lines** are skipped.
4. **One row per cell** follows, parsed according to the detected column count.

**Accepted column formats (auto-detected):**

| Columns | Format | Notes |
|---|---|---|
| 7 | `num  ix  iy  iz  mx  my  mz` | cell id, integer lattice indices, per-axis material indices (anisotropic) |
| 5 | `num  ix  iy  iz  m_index` | cell id, integer lattice indices, single material index |
| 4 | `ix  iy  iz  m_index` | integer lattice indices, single material index (no cell id) |

The `ix iy iz` are **integer lattice coordinates**; the physical cell size `d` is applied separately (see [Discretization](#discretization)). The material index (`m_index`, or `mx my mz`) selects the corresponding `.m` file when `dielcomp_option = fromshapefile`.

#### `Cells.dat` (alternative geometry, activated with `cells` keyword)

One row per cell:
```
x(m)  y(m)  z(m)  Sc(m)  m_index  block_num
```

#### `SimShapes.dat` (for `shape_list ≥ 1`)

One entry per line:
```
path/to/shape.dat : info_label  effective_radius
```
Example:
```
inputs/shapes/p0004/shape.dat : p0004  0.400000000
```

---

## Running MIDAS

MIDAS uses MPI for parallelism. Launch with:

```bash
mpirun -np <Nprocs> ./midas
```

All processes read the same `inputs/Simulation_data.dat` automatically.

**Important constraint for CBFM/MLCBFM:**
The number of MPI processes must not exceed the number of blocks (`Nblocks`). If `Nprocs > Nblocks`, the code prints a performance error and exits:
```
Performance Error : Nprocs = X > Nblocks = Y ! Please restart with fewer processors !
```

The geometry is discretized once (at the highest frequency) and then the solver loops over all requested frequencies.

---

## Output Files

All output is written to a subfolder of `<Outfld_name>`, named automatically from the scatterer type and size:

| Folder / File | Contents | Condition |
|---|---|---|
| `Simulation_data.dat` | Copy of the input configuration | always |
| `IncScattDirs.dat` | List of all incident and scattering directions | always |
| `Cells.dat` | Voxel positions, sizes, material indices, block indices | always |
| `Blocks.dat` | Block composition and extensions | CBFM/MLCBFM only |
| `S_files/` | Scattering matrix files per incident direction and frequency | `FFA=1` and `wr_Sij=1` |
| `Q_files/` | Scattering efficiency files | `FFA=1` and `wr_Qij=1` |
| `Es_files/` | Scattered electric field | `FFA=0` |
| `Ei_files/` | Incident electric field | `FFA=0` |
| `Sol_files/` | Internal fields and/or impedance matrices | `save_Eint=1` or `save_Zc=1` |
| `Analysis/` | Debug logs and memory tracking (`TrackAllocate_j<rank>.dat`) | `debug_mode=1` |

### Scattering Matrix File Naming

Text files written to `S_files/`:
```
Smtable_<freq><unit>_kt<kkt>_<method>.dat
```
Example: `Smtable_9.40GHz_kt0001_CBFM-E.dat`

Each file starts with two header lines: the incident direction and the number of grid receivers, then the column names.
```
THETA = <theta_i>; PHI = <phi_i>; BETA = <beta>; NRX = <NRX>
theta  phi  Re(Svv)  Im(Svv)  Re(Svh)  Im(Svh)  Re(Shv)  Im(Shv)  Re(Shh)  Im(Shh)
```
These are followed by one row per scattering direction. Rows `1:NRX` are the receiver grid. The rows after `NRX` are extra receivers in the exact forward and backward directions of every incident direction not already on the grid. They are used by the orientation-averaging tools for the exact Θ = 0° and 180° values.

In `Svh`, the first letter is the incident polarization and the second the received one.

For multi-frequency runs, files are prefixed with `Sim<n>_` (e.g., `Sim2_Smtable_...`).

### Scattered Field File Naming (`FFA = 0`)

When the scattered field path is selected, the scattered and incident fields at the receivers are written per incident direction:

```
Es_files/Esca_<freq><unit>_kt<kkt>_<method>.dat     ← scattered field
Ei_files/Einc_<freq><unit>_kt<kkt>_<method>.dat     ← incident field at receivers
```

Each file has a header row, then one row per scattering direction with the V/H polarization components:
```
theta  phi  Re(Evv)  Im(Evv)  Re(Evh)  Im(Evh)  Re(Ehv)  Im(Ehv)  Re(Ehh)  Im(Ehh)
```
As with the S-matrix files, multi-frequency runs prefix the name with `Sim<n>_`.

---

## Post-processing: Orientation-Averaged Mueller Matrix

The MATLAB tools in [`tools/orientation_averaging/`](../tools/orientation_averaging/) compute the orientation-averaged 4×4 Mueller (phase) matrix of a particle from a single MIDAS run. The output is given versus scattering angle Θ = 0–180°, in the Bohren & Huffman / ADDA convention.

The run must have `FFA = 1` and `wr_Sij = 1`. Use `wr_Qij = 1` as well, since the validation checks read `Q_files/`. A uniform receiver set (`NumIntType_r = un`) is recommended. To use the tools, set the run folder in `run_midas_orientavg.m` and run the script. For a multi-frequency run, choose the frequencies to process with `FREQS` (in GHz; `[]` processes all of them). See the [tool README](../tools/orientation_averaging/README.md) for the options, outputs and validation checks.

---

## Batch Runs Over Multiple Shapes

Set `shape_list = 1` (or `2`) in `Simulation_data.dat` and provide `inputs/SimShapes.dat`.

- `shape_list = 1`: output folder name uses `info_label` and effective radius.
- `shape_list = 2`: output folder name also appends any suffix found in the shape file path.

MIDAS will loop over all entries in `SimShapes.dat` and produce a separate output subfolder for each shape.

---

## Dielectric Composition Summary

The `dielcomp_option` controls how a refractive index is assigned to each cell at each frequency:

```
DielComposition(m_lambdas, Cells)
```

- `fromonlymfile`: all cells share the same `m` value at each frequency.
- `fromshapefile` / `fromdielcompositionfile`: each cell has an index `n_diel` pointing to a row in `m_lambdas`.
- `fromdieltable`: `m_lambdas` is populated from a structured table file; supports both `m` and `eps` input formats.
- `random1` / `random2`: still under development; the run stops with a message.

The subroutine is called inside the frequency loop, so frequency-dependent dielectric values are correctly applied at each frequency step.
