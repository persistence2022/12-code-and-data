# Mathematical models and prediction analysis

This directory contains the numerical implementation and scientific inputs for the positive-energy ring family, target-weighted probe design, conditional observation-noise studies, response-map comparisons and fixed-material-point stress assessment.

MATLAB R2024b and Signal Processing Toolbox are required. Computations use one MATLAB thread. The code contains the study algorithms and uses MATLAB library functions without redistributing toolbox implementations.

Use this directory as the MATLAB current folder.

```matlab
run_study('status')
run_study('core', fullfile(tempdir,'connection_core'))
run_study('design', fullfile(tempdir,'connection_design'))
run_study('prediction', fullfile(tempdir,'connection_prediction'))
```

Each calculation requires a new output directory. Input and algorithm identities are checked against `Resources/input_manifest.json` and `Resources/algorithm_manifest.json`. `status` checks availability and identity. It does not execute finite-element analysis or establish agreement of numerical results.

| Action | Calculation |
| --- | --- |
| `core` | Exact linear recoverability examples, centered histories, range-power homogeneity, interval decision bounds and prediction-error identities |
| `family` | All 72 nominal ring configurations, 61 distinct stiffness matrices, 12 load phases and three time resolutions |
| `design` | Spectral, diagonal, bounded-quota and integer design risks, including all 924 six-slot subsets |
| `prediction` | Refit the shared 27-state affine, quadratic, trilinear and Gaussian-process maps and evaluate them with the two six-probe local models on four prescribed paths |
| `prediction_controls` | Expanded Gaussian-process optimization, three physical regularization levels and fourfold rotational averaging |
| `stress` | Reconstruct and count stress histories at 96 fixed beam sections and 128 material angles for four prescribed paths |
| `noise` | Regenerate the equal-energy synthetic-noise study with the two-gain and full-operator models |
| `noise_mixed` | Regenerate the mixed-amplitude synthetic-noise study with the matched isotropic and full-operator models |
| `noise_summary` | Recalculate acceptance and conditional interval summaries from the complete supplied noise result tables |
| `noise_check` | Exercise the complete equal-energy noise workflow on one operator, one path and two draws at each of two noise levels |

The two complete noise actions each evaluate 360,000 rows. The Twister seed is 20261020 for the theoretical checks, 20261021 for the equal-norm design and 2026102007 for the mixed-amplitude design. The paired Monte Carlo calculation in the package root uses the equal-norm observations. Their fitting and query timings depend on the execution environment. Scientific quantities are the equality targets. `noise_check` is an algorithm check and does not reproduce the complete study.

The default-connection predictions and controls concern the original reduced-integration finite-element configuration. They are distinct from the enhanced-configuration engineering example. The 27 unique calibration states determine all preprocessing and fits. The last three acquisition states are repeat controls and are excluded from these fits. The local transfer models use six signed perturbation observations and a common known baseline, so their information budget is reported separately from the 27-state maps.

The ring configurations and simulated observation errors are numerical experiments. Each fit is shared across paths within a draw. The three operators are fixed strata. The central 95% demand ranges describe conditional observation-error ensembles. Reference inclusion and the regret-bound condition are reported separately and jointly.

For force histories, the demand normalization is 34,000 N in the finite-element comparisons and 1 N in the mathematical family. Fixed-point normal stresses use the common scale 34,000 divided by the bolt area in square millimetres. The range-power sum measures relative cyclic demand.

`Data/Raw` contains finite-element endpoint and section-resultant tables. The acquisition identifiers distinguish the default-connection baseline, calibration radius, prescribed path and loading radius. `Data/Derived` contains assembled response arrays, operator-family histories, probe-design inputs and retained numerical result tables. Both branches preserve their topic subdirectories. Acquisition values, row order and beam-section identifiers are preserved. `Resources` contains their public relative paths and identities. `Code/Models` contains numerical kernels. `Code/Analysis` combines them into the listed calculations. No network access or historical project directory is needed.

Finite-element input generation, solver replay and mechanical-field reconstruction are supplied in `Mechanical_Models` at the distribution root. Solver replay requires the stated Abaqus environment and licenses. The enhanced-configuration predictor comparison is supplied separately in `Enhanced_Example` and uses its own complete scientific input set.
