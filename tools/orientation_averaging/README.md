# Orientation-averaged Mueller matrix (MATLAB)

These MATLAB scripts turn the amplitude scattering matrices of a MIDAS run (`S_files/`) into the **orientation-averaged 4×4 Mueller (phase) matrix**. The matrix is given versus scattering angle Θ = 0:dΘ:180°, in the Bohren & Huffman convention that ADDA also uses, so the output can be compared with ADDA directly.

The method relies on this fact: for a fixed target, averaging over all orientations is the same as averaging over all (incident, scattering) direction pairs that share the same mutual angle Θ. The transmitter set crossed with the receiver set of a single MIDAS run is therefore a complete orientation sample. No particle rotations and no MIDAS→ADDA frame mapping are needed. Each pair is rotated into its own scattering plane before averaging. The full derivation is in the header of `midas_mueller_orientavg.m`.

---

## Requirements

**MATLAB R2019a or newer.** No toolbox is needed.

**A MIDAS run with the far-field outputs.** In `Simulation_data.dat`:

| Parameter | Value | Why |
|---|---|---|
| `FFA` | `1` | S matrices are computed |
| `wr_Sij` | `1` | One `S_files/Smtable_*.dat` per incident direction |
| `wr_Qij` | `1` (recommended) | `Q_files/Qidtable_*.dat` is used by the validation checks |
| `NumIntType_r` | `un` (recommended) | Uniform receiver grid; see the warning below |

The run folder must also contain `IncScattDirs.dat`, which MIDAS always writes.

> **Use a uniform (`un`) receiver set.** Receivers taken from the same Lebedev rule as the incident set share its octahedral symmetry. The pairwise angles then collapse onto a few discrete values, so many Θ bins end up empty or dominated by a few incident directions. The driver detects this and flags those bins as unreliable.

---

## Quick start

1. Add this folder to the MATLAB path, or `cd` into it.
2. Open `run_midas_orientavg.m` and edit the settings block:

   ```matlab
   SIM_DIR     = 'path/to/MIDAS/run/folder';  % folder that contains S_files/ and IncScattDirs.dat
   METHOD      = 'CBFM-E';                    % method tag in the file names: CBFM-E | MoM | RGE
   FREQS       = [];                          % frequencies to process, in GHz: 165 or [89 165]; [] -> all
   DTHETA      = 1;                           % bin width in degrees
   TAG         = '';                          % '' -> built from IncScattDirs.dat, e.g. 974LB_6697UN
   INC_WEIGHTS = 'auto';                      % auto | lebedev | equal | product | voronoi
   DO_CHECKS   = true;                        % resolution sweep + half-sample test
   ```

3. Run the script. For each selected frequency, the results are written to `SIM_DIR`. `<TAGf>` is `TAG` followed by the frequency, e.g. `974LB_6697UN_165.00GHz`:

   | File | Contents |
   |---|---|
   | `MIDAS_orientavg_mueller_<TAGf>.txt` | ADDA-style table: Θ, the 16 Mueller elements (row order), the ratios P12/P11, P22/P11, P33/P11, P34/P11, P43/P11 and P44/P11, the normalised phase function p11, `neff` and a `reliable` flag |
   | `MIDAS_orientavg_<TAGf>.mat` | The full result struct `R` (all fields are described in `midas_mueller_orientavg.m`) and the frequency `f_Hz` |
   | `figures/MIDAS_orientation_average_<TAGf>.png` | Phase function, polarization ratios, and sampling/symmetry diagnostics |

**Multi-frequency runs.** The list of frequencies is read from `qtable_<METHOD>.dat`, which has one row per frequency, so this file must be in `SIM_DIR`. For each frequency selected in `FREQS`, only the matching `Sim<n>_Smtable_*` and `Sim<n>_Qidtable_*` files are read. If a requested frequency is not in the run, the script stops and lists the available ones. A single-frequency run works the same way, without the `Sim<n>_` prefix.

The functions can also be called directly:

```matlab
R = midas_mueller_orientavg(SIM_DIR, 'Method', 'CBFM-E', 'dTheta', 1);
semilogy(R.Theta, R.p11)
% multi-frequency run: select one frequency's files, e.g. the 9th frequency
R9 = midas_mueller_orientavg(SIM_DIR, 'Pattern', 'Sim9_Smtable_*_CBFM-E.dat');
```

---

## Incident-direction weights

Each incident direction gets a quadrature weight. By default (`'auto'`), the rule is picked from the `Dist Type` written in `IncScattDirs.dat`:

| `Dist Type` | Weights |
|---|---|
| `lb` | Lebedev weights, for any of the 32 Lebedev sizes |
| `sd` | Equal weights (spherical t-design) |
| `un` | Product-grid weights (∝ sin θ) |
| anything else (e.g. `rf`) | Spherical Voronoi cell areas |

`'IncWeights'` overrides the automatic choice, either with a rule name or with a numeric vector of weights (one weight per incident direction, in file order). Receiver weights follow the same logic (`'RxWeights'`).

---

## Validation printed by the driver

The driver prints a few checks with every run. They tell you whether the average can be trusted:

| Check | What it tests | Expected |
|---|---|---|
| (1) Weighted `Qidtable` | Weights are attached to the right incident directions | Matches MIDAS's own `qtable_<METHOD>.dat` (when the same rule is used) |
| (2) ∫S11 dΩ / Q_sca | Receiver weights and the Mueller construction | Constant across incident directions (std/mean ≈ 0) |
| (3) g | Asymmetry parameter from the averaged curve | Close to the Q_sca-weighted ⟨g⟩ |
| (4) Block symmetry | Scattering-plane rotation and orientation sampling | The 8 off-block elements ≈ 0, P21 = P12 and P43 = −P34 |
| (5) Sampling | Effective number of incident directions per Θ bin (`neff`) | Bins with `neff` ≥ 25 % of the incident directions are flagged `reliable` |
| (6) Resolution sweep | Sensitivity to the bin width (dΘ = 1, 2, 3, 5°) | Stable g and p11 |
| (7) Half-sample test | Convergence of the orientation sample (odd vs even incident directions) | Small p11 difference. Not meaningful for Lebedev sets |
| (8) Optical theorem | Exact forward/backward rows (extra receivers after `NRX`) | Im(forward co-pol) / Q_ext constant across incident directions |

Checks (1), (2) and (8) need `Q_files/`, so the run must use `wr_Qij = 1`.

**Exact end points.** MIDAS writes extra receiver rows after the `NRX` grid rows of each `Smtable` file: the forward and backward directions of every incident direction that is not already on the receiver grid. These rows are used to replace the Θ = 0° and 180° bins by their exact values (option `'ExactEnds'`, on by default). Files written before these rows were added are still read, and their end bins stay binned.

---

## Binned vs interpolated average (optional)

`midas_mueller_orientavg_interp.m` computes the same average in a different way. Instead of collecting the receivers that fall in each Θ bin, it interpolates each incident direction's far field onto exact scattering cones. This gives point values at every Θ and avoids sparse bins near 0° and 180°. It requires a full (θ, φ) product receiver grid (`un`).

`compare_orientavg_bin_vs_interp.m` runs both methods on one simulation and overlays the results. In the interior of the Θ range they should agree closely. A systematic gap means either the receiver grid is too coarse (interpolation error) or the bins are too wide (binning error).

---

## Files

| File | Role |
|---|---|
| `run_midas_orientavg.m` | **Driver script**: settings, validation, output files and plots |
| `midas_mueller_orientavg.m` | Orientation average by weighted binning in Θ (main function) |
| `midas_mueller_orientavg_interp.m` | Orientation average by interpolation onto scattering cones |
| `compare_orientavg_bin_vs_interp.m` | Script comparing the binned and interpolated averages |
| `read_smtable.m` | Reads one `S_files/Smtable_*.dat` file |
| `read_incscattdirs.m` | Reads the incident and receiver sets from `IncScattDirs.dat` |
| `incident_weights.m` | Quadrature weights of the incident directions |
| `receiver_weights.m` | Solid-angle weights of the receiver directions |
| `sphere_quadrature_weights.m` | Chooses the weighting rule (Lebedev / equal / product / Voronoi) |
| `sphere_product_weights.m` | Weights of a (θ, φ) product grid |
| `lebedev_rule.m` | Lebedev rules (all 32 sizes) |
| `match_directions.m` | Matches two direction lists within an angular tolerance |
| `mueller_from_ampl.m` | 2×2 amplitude matrix → 4×4 Mueller matrix (Bohren & Huffman) |
| `mueller_on_cone.m` | Mueller matrix at points of the scattering cone around one incident direction |
| `fwbk_exact.m` | Exact forward (Θ = 0°) and backward (Θ = 180°) values |
