# Section 4 simulation code and numerical checkpoints

This package accompanies the numerical study in Section 4 of the IJMS manuscript on a preload-dependent three-degree-of-freedom metal-rubber/piezoelectric vibration isolator. It contains the original numerical model, controller-selection implementation, final H-infinity benchmark, and numerical checkpoints used to verify recomputation. It contains no Section 5 physical experiment records.

## Requirements and execution

Validated environment: MATLAB R2026a on Windows. Full recalculation requires Optimization Toolbox (synthetic branch-parameter recovery), Control System Toolbox and Robust Control Toolbox (H-infinity synthesis). MATLAB itself implements the remaining linear algebra, integration, FIR fitting and discrete Riccati iteration. GNU Octave and earlier MATLAB releases have not been validated.

Unzip or clone the entire package into a writable folder, change MATLAB's current folder to it, then run:

```matlab
report = run_section4('all');
```

This recomputes synthetic parameter recovery, coupled mechanics, the internal model-omission comparison, all 255 preload/controller candidates, and the final five-controller benchmark. It compares the results with supplied checkpoints and writes `results/verification_report.json` and `results/run_log.txt`. Optimization runtime depends on the computer. Solver/version differences may affect H-infinity optimization; the code reports a checkpoint mismatch instead of silently accepting it.

For a fast integrity and consistency check of the saved checkpoints, without recomputation or toolbox-dependent synthesis:

```matlab
report = run_section4('verify');
```

The `verify` mode does **not** claim a fresh simulation. Both modes write only within this package. Synthetic recovery graphics are written to `core/results/`; other generated results go to `results/`. Original submitted Word documents and figures are not required or modified.

## Correspondence to the manuscript

| Manuscript material | Implementation and numerical outputs |
| --- | --- |
| Section 4.1, branch-parameter recovery | `core/run_virtual_metal_rubber_calibration.m`; seven amplitude/frequency conditions, random seed 20261020, 200 synthetic records; `virtual_metal_rubber_parameter_recovery.csv` |
| Section 4.2, Tables 1 and 2 | `core/preload3dof_default_parameters.m`; geometry, inertia, material/piezoelectric parameters, normalization, frequency grids and constraints |
| Section 4.3, preload dependence and controlled omissions | `core/preload3dof_analyze.m`, `core/run_matched_model_omission_study.m`; 17 common-preload points and the asymmetric preload plane; `matched_model_omission_study.csv` |
| Section 4.4, full MIMO paths and structural penalties | Mechanical response fields in `preload_3dof_results.mat` and `best.structure_weight` in `section4_control_results.mat` |
| Section 4.5 and Supplementary Methods S8 | `benchmark/run_hinf_comparison.m`; final Passive/Decentralized LQR/Full MIMO LQR/H-infinity/Structured FIR comparison; `method_comparison.csv`, `facts.json`, `comparison_results.mat` |
| Section 4.6, joint selection | `core/preload3dof_section4_control.m`; 17 preloads x 5 voltage penalties x 3 structural mixtures, 82 training and 81 interleaved selection frequencies; `objective_cube`, `best` and stability checks |

`expected/` contains reference numerical checkpoints, not a substitute for running the source. The core controller routine retains its original intermediate comparison with an unstructured FIR. The final manuscript replaces that intermediate comparison with the H-infinity benchmark in `benchmark/`; use `results/method_comparison.csv` for the final manuscript comparison. The wrapper builds benchmark inputs from the newly computed physical model and FIR coefficients.

The common controller-evaluation seed is 240517. Nominal comparison: 620 N, 500 Hz sampling, 8 s duration with the first 2 s excluded, and a 60 V physical peak-voltage limit. Parameter assessment uses 36 matched prescribed samples with fixed controller coefficients and coordinate transforms. The expected structured-FIR attenuation is approximately 14.965 dB in frequency and 15.475 dB in time; the corresponding H-infinity values are 11.379 and 12.212 dB. These outcomes apply to the stated numerical settings.

## Scope and data interpretation

The Section 4.1 observations are generated with synthetic noise. The model-omission comparison uses the full numerical model as an internal reference. Neither is independent experimental validation. Section 5 physical measurements are outside this code archive, and this repository alone does not provide their raw data.

Optional `benchmark/plot_hinf_comparison.m` redraws the source benchmark plots after a full run. Its historical Figure_12/Figure_15 filenames precede final manuscript renumbering; final manuscript control comparison is Figure 10. The archived numerical code is not a replacement for the submitted figure artwork or its layout. `core/plot_preload_stiffness_damping_atlas.m` is an optional visualization of synthetic recovery outputs.

`PROVENANCE.json` records source-file origins and packaging changes. Changes to supplied numerical scripts are limited to portable paths and output routing. `SHA256SUMS.txt` records release-file checksums. Verification evidence is in `verification/`.

Contact: Jiaxi Jin, jinjiaxixz@163.com.

No software license has been selected on the authors' behalf. Public access to source and numerical checkpoints does not by itself grant an open-source license. Authors can add a license when they decide the reuse terms.
