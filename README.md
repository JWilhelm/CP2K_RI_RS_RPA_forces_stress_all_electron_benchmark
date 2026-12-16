# Forces and stress tensor of RI-RS RPA with k-points for GAPW (all-electron): benchmark

Inputs, outputs and scripts for the CP2K pull request that adds the analytic forces and the analytic stress tensor of `&WF_CORRELATION&RI_RS_RPA` for GAPW (all-electron calculations).

## What is tested

`RI_RS_RPA` computes the RPA total energy E = E^DFT − E^xc + E^EXX + E_c^RPA with k-points using the real-space resolution of the identity (RI-RS). In the current CP2K master its analytic forces and stress tensor exist for GPW (pseudopotentials) only; this pull request adds them for GAPW.

Every analytic force component and every component of the analytic stress tensor is compared with central finite differences of the RPA total energy (CP2K `RUN_TYPE DEBUG`). Each test case is run with the two steps `DX` 0.002 and 0.001 bohr, and the two finite-difference values are combined by Richardson extrapolation, (4 f(0.001) − f(0.002)) / 3. The cells are distorted and the atoms are displaced, so that forces and stress are far from zero.

## Test set

| case | system | k-mesh |
|---|---|---|
| `regtest07` | H₂, all-electron, GAPW, AUTO_RI (input of the new regression test) | 3x3x3 |
| `H2_all_electron` | H₂, all-electron, GAPW, s and p functions | 4x4x4 |
| `Li_bcc_1000K` | Li₂ (bcc), all-electron, Fermi-Dirac smearing at 1000 K | 4x4x4 |
| `Be_hcp_1000K` | Be₂ (hcp), all-electron, Fermi-Dirac smearing at 1000 K | 4x4x4 |
| `LiH_all_electron_Li_GTH_H` | LiH, Li all-electron and H with a GTH pseudopotential | 4x4x4 |

All five test cases are reported in the section "Result".

## Folders and files

| folder or file | content |
|---|---|
| `finite_differences/<case>_dx0.002`, `finite_differences/<case>_dx0.001` | `run.inp` and `run.out` of the finite-difference run of each test case with this pull request, one folder for each step |
| `finite_differences/make_fd_inputs.py` | writes the inputs of all test cases |
| `finite_differences/analyse_fd.py` | prints all force and stress components of a test case: numerical (Richardson), analytic, difference |
| `regression_test/this_pull_request/` | input and output of the new regression test `07_RIRS_RPA_PBE_H2_all_electron_GAPW_forces_stress.inp` with this pull request |
| `regression_test/current_master/` | the same input with the current CP2K master, which stops with "RI_RS_RPA forces and stress are not implemented with GAPW" |
| `production_check_Li/` | `run.inp`, `run.out`, basis set file and potential file of bcc Li with production settings |
| `e_scan_Li/` | RPA energy runs of bcc Li at several lattice constants for the equation of state, and `pressure_from_energies.py` |
| `collect_table.py` | writes `table_all_test_cases.md` |
| `table_all_test_cases.md` | table of all test cases |

## Result

Largest deviation of the analytic values of this pull request from the finite differences, over all components:

| case | max. force deviation (Ha/bohr) | max. stress deviation (bar) | largest stress component (bar) |
|---|---|---|---|
| `regtest07` | 6.7e-9 | 0.004 | 43980 |
| `H2_all_electron` | 4.3e-8 | 0.13 | 16499 |
| `Li_bcc_1000K` | 1.3e-8 | 0.10 | 48392 |
| `Be_hcp_1000K` | 2.2e-7 | 2.4 | 86202 |
| `LiH_all_electron_Li_GTH_H` | 1.2e-7 | 0.73 | 108103 |

Forces and stress agree with the finite differences in all five test cases. The largest stress deviation, 2.4 bar for Be₂, is 3e-5 of the stress; for this case the two finite-difference steps differ from each other by a similar amount, so the deviation is at the level of the finite-difference error.

Example, Li₂ (bcc) all-electron at 1000 K:

| | finite differences | current CP2K master | this pull request |
|---|---|---|---|
| force on atom 1, x (Ha/bohr) | 0.00117846 | not implemented | 0.00117845 |
| force on atom 1, y (Ha/bohr) | −0.00090911 | not implemented | −0.00090911 |
| stress xx (bar) | −48392.245 | not implemented | −48392.244 |
| stress xy (bar) | 6169.042 | not implemented | 6169.048 |

## Production check: bcc Li

`production_check_Li/` holds one calculation of bcc Li (primitive cell, a = 3.44 Å) with the settings of an RPA lattice-constant study: all-electron with the QZ-RPA-AE basis set and the GTH-HF-AE all-electron potential, cutoff 2400 Ry, Fermi-Dirac smearing at 1000 K, 12x12x12 k-mesh, `RI_AO_RATIO 5`, `RS_AO_RATIO 16`. The `ENERGY_FORCE` run with analytic stress takes 38 min on one node. Its total energy equals the total energy of the energy-only run within 2e-8 Ha, and one third of the trace of the stress tensor is −1613 bar.

## Pressure against the equation of state

The pressure from the analytic stress tensor of the production check is compared with −dE/dV from the RPA total energies of `e_scan_Li/` at a = 3.40-3.48 Å.

RPA total energies of the primitive cell (same input, RI-RS grid of a = 3.44 Å, energy-only runs):

| a (Å) | E (Ha) |
|---|---|
| 3.40 | −7.5932202959 |
| 3.42 | −7.5932373349 |
| 3.44 | −7.5932341631 |
| 3.46 | −7.5932112782 |
| 3.48 | −7.5931694437 |

A polynomial fit of E(V) of degree 3 (degree 4) gives p = −dE/dV = −1612.9 bar (−1612.8 bar) at a = 3.44 Å. One third of the trace of the analytic stress tensor is −1613.2 bar, so the two agree to 0.3 bar.

## How to rerun the scripts

```
cd finite_differences
python3 make_fd_inputs.py            # writes <case>_dx0.002/run.inp and <case>_dx0.001/run.inp
python3 analyse_fd.py Li_bcc_1000K   # all components of one test case (several case names are possible)
cd ..
python3 collect_table.py > table_all_test_cases.md
cd e_scan_Li
python3 pressure_from_energies.py    # -dE/dV at a = 3.44 Å against the analytic stress
```

The scripts read the `run.out` files of this repository; `pressure_from_energies.py` needs numpy.
