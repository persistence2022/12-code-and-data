# When does calibration determine peak cyclic bolt demand in preloaded ring flanges?

[Code and data on GitHub](https://github.com/persistence2022/12-code-and-data.git)

Each module contains its numerical inputs and reference outputs. Use the top-level MATLAB entry point for the ring and flange models and the Python scripts under Additional_Analyses for the phase, location, regression and sampling studies.

## Software and data retrieval

Use MATLAB R2024b with Signal Processing Toolbox for `rainflow`. The Gaussian process fits use `fminsearch` for Nelder-Mead optimization. For a repository checkout with Git Large File Storage, install Git LFS before cloning and run `git lfs pull` from the repository root. Keep file contents and line endings intact. The module manifests use SHA-256 checksums. The full `family_arrays.mat` file occupies 201,964,637 bytes.

## Reproduction sequence

Set the MATLAB current folder to the directory containing `run_research.m`. The function resolves data paths from its own location and restores the MATLAB search path, random stream and thread limit. Use a new output folder for each calculation. The following commands share a fresh parent directory.

```matlab
out = tempname;
mkdir(out)
run_research('mathematical','status')
run_research('enhanced','status')
run_research('mechanical','status',fullfile(out,'inputs'))
run_research('mathematical','core',fullfile(out,'theory'))
run_research('enhanced','core',fullfile(out,'algorithms'))
run_research('mathematical','noise_check',fullfile(out,'noise_check'))
```

The status actions check file identities. The two core actions exercise the mathematical and prediction algorithms. The small noise calculation tests the fit, prediction and counting sequence on one operator and one path.

```matlab
for action = ["family" "design" "prediction" "stress" "prediction_controls" "noise_summary" "paired"]
    run_research('mathematical',action,fullfile(out,action));
end
run_research('mechanical','all',fullfile(out,'mechanics'));
run_research('enhanced','prediction',fullfile(out,'P3'));
run_research('enhanced','fields',fullfile(out,'fields'));
[stability,forces] = compare_resolution(fullfile(out,'sampling'));
factors = run_research('enhanced','decomposition',fullfile(out,'peak'));
```

The mathematical module treats the ring family, observation design and default finite-element configuration. The mechanical module reconstructs local fields, work-conjugate compliance, force and stress histories and their refinement controls. The enhanced module fits the P3 predictors, evaluates their demands and reconstructs the interface and cycle-closure diagnostics.

## Results and data

| Analysis | Scientific inputs | Main outputs in the example above |
| --- | --- | --- |
| Ring family | `Mathematical_Models/Code/Models` and the prescribed ring parameters | `family/configuration_results.csv` and `family/axial_equivalence_ambiguity.csv` |
| Six-query design | Three target histories in `Mathematical_Models/Data/Derived/Probe_Design` | `design/candidate_subsets.csv` and `design/information_matrices.csv` |
| Observation noise | Two result and interval table pairs in `Probe_Design` | `noise_summary/acceptance_summary.csv`, `noise_summary/conditional_interval_summary.csv` and `paired/paired_precision.csv` |
| Default connection | Endpoint and section tables in `Mathematical_Models/Data/Raw` and assembled responses in `Data/Derived/Default_Connection` | `prediction/prediction_metrics.csv`, `stress/fixed_stress_metrics.csv` and `prediction_controls/prediction_controls.csv` |
| Mechanical reconstruction | `Mechanical_Models/Raw` and `Mechanical_Models/Protocol` | Topic directories in `mechanics` corresponding to `Mechanical_Models/Derived/Computed` |
| Enhanced connection | `Enhanced_Example/Data/Raw`, `Resources/scientific_configuration.json` and `Data/Derived/model_inputs.json` within that module | `P3/prediction_metrics.csv`, `P3/independent_path_sampling.csv` and `peak/peak_factors.csv` |
| Contact and closure | `Enhanced_Example/Physical_Fields/Raw` and `field_definitions.json` | `fields/field_quality.csv` and the contact and closure tables for 65, 129 and 257 endpoints |

The finite-element data represent deterministic numerical responses. Each section follows the same initial material coordinate through its history. The bolt-force target averages twelve sections. The stress target uses 128 fixed angles per section. Rainflow counting precedes maximization across locations. The force and stress scales are 34,000 N and 34,000 divided by the circular area in square millimetres, respectively. Stress is in MPa. The ring family uses a 1 N force scale. The exponents are 3 and 5. Ratios and regrets are fractions unless the column names specify percentages or percentage points.

## Observation errors and paired precision

The mathematical checks and enhanced prediction tests use Twister seeds 20261020 and 20261022. The equal-norm and mixed-amplitude experiments use seeds 20261021 and 2026102007. Each draw supplies the same candidate-slot errors to every competing design and model within that experiment. The summary actions read the retained tables. To regenerate both experiments and compute paired precision directly from the new equal-norm draws, use the following commands.

```matlab
run_research('mathematical','noise',fullfile(out,'equal'));
run_research('mathematical','noise_mixed',fullfile(out,'mixed'));
addpath('Paired_Design')
precision = paired_design_precision(fullfile(out,'equal','noise_results.csv'), ...
    fullfile(out,'paired_from_draws.csv'));
```

Each experiment has 360,000 rows from three operators, five noise levels, 100 draws, five designs, two models, twelve phases and two exponents. Model 2 is the unrestricted map. Model 1 uses two gains in the equal-norm experiment and a single matched gain in the mixed-amplitude experiment. Designs 2 and 5 are the balanced and target-weighted six-query allocations. The three design phases have indices 1, 5 and 9. The nine remaining phases share a fit within each draw. The paired calculation averages within each draw and assigns equal weight to the three fixed operators. The reported standard error measures Monte Carlo variability in the difference between acceptance percentages.

The 2.5th and 97.5th percentiles are computed separately for each bolt and for the maximum. At zero noise the limits coincide. Inclusion then allows 1024 floating-point spacings at the largest reference or predicted demand in the group. Positive-noise inclusion uses the unmodified interval limits. Runtime columns record measured computational costs and depend on the host.

## Enhanced calibration and demand decomposition

The four global maps share 27 unique calibration states. Three additional repeat controls are excluded from fitting. Two local comparators use six signed probes. The enhanced prediction action evaluates the 257 prescribed P3 endpoints. The 129- and 65-endpoint solutions have their own finite-element histories. The decomposition action reads the retained reference and prediction tables. To drive it directly from a new fit, use the following commands.

```matlab
addpath('Peak_Decomposition')
refitted = decompose_peak_demand(fullfile(out,'P3'),fullfile(out,'peak_from_fit.csv'));
```

`Peak_Decomposition/peak_factors.csv` reports reference and predicted spans at the reference maximum in N or MPa. The span power, normalized count and spatial maximization factors multiply to the peak demand ratio. The range-matched diagnostic rescales each fixed-location prediction to its reference span and repeats the counting. Indices start at one. Stress indices vary first by angle, then by section and bolt.

## Optional input reconstruction and finite-element analysis

The MATLAB function `compare_resolution` refits the P3 predictors using the same 27 calibration states and evaluates the independently solved 129- and 257-endpoint paths. It writes `force_range_resolution_diagnostic.csv` for the eight bolt ranges and `resolution_stability.csv` for the 22 output, method and exponent combinations.

The [stretch precision guide](Stretch_Precision/README.md) describes an independent check with Python 3.10 or later and its standard library. Run `python Stretch_Precision/segment_precision.py ../stretch_results` to reconstruct the 384 segment responses and 32 bolt averages and compare the retained coordinates with full probe exports.

The supplied MATLAB calculations use the archived numerical arrays and response tables. For rebuilding inputs, use Python 3.9 or later with NumPy. A suitable setup is Python 3.12 with NumPy 2.3.5. From a shell in this directory, the second command builds a new JSON file from the enhanced raw tables.

```text
python -m pip install numpy
python Enhanced_Example/Code/prepare_enhanced_inputs.py ../P3_inputs.json
```

Fresh solves and native output extraction use a licensed Abaqus/Standard 2025 installation and Abaqus Python. The [mechanical guide](Mechanical_Models/README.md) gives the dependency order and a dry run for the enhanced baseline and four branches. The solver jobs used eight CPUs and 7168 MiB per job. The reported MATLAB timings used one computation thread on an Intel Core i9-14900KF workstation with 32 logical processors and 31.76 GiB of memory. The paired query study used three warmups and 21 timed pairs with alternating order. Its timing boundary includes input normalization, eight force predictions and counting for both exponents.

## Prediction errors, probe design and symmetry pooling

The data folder is the repository root. Use a writable working copy of the archive with Python, NumPy and SciPy installed. The affine and contact calculations use Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. Run these commands from the directory containing this file. Each script writes the corresponding results beside its source and replaces tables with the same names. The archived simulation outputs are read only.

```text
python -B Additional_Analyses/P3_cycles.py .
python -B Additional_Analyses/ring_design.py .
python -B Additional_Analyses/section_response.py .
python -B Additional_Analyses/study/pooled_model.py .
python -B Additional_Analyses/study/path_sensitivity.py .
python -B Additional_Analyses/study/decision_rules.py .
python -B Additional_Analyses/study/opposite_phase.py .
python -B Additional_Analyses/study/temporal_sampling.py .
python -B Additional_Analyses/study/affine_diagnostics.py .
python -B Additional_Analyses/variable_blocks.py
```

| Analysis | Output under `Additional_Analyses` |
| --- | --- |
| Finite and repeating counts, start phases and span matching | `P3_cycles.csv` |
| Axial equivalence, target weights and paired precision | `ring_demand.csv`, `probe_design.csv`, `paired_estimates.csv` |
| Local errors, ranking and stress reconstruction | `P3_range.csv`, `P3_ranking.csv`, `default_stress.csv` |
| Pooled regression and grouped diagnostics | `study/pooled_comparison.csv`, `study/grouped_diagnostic.csv`, `study/training_screen.csv` and `study/histories` |
| P1 cycle boundaries, beam refinement and angular grids | `study/consecutive_cycles.csv` and `study/angular_sensitivity.csv` |
| Additional load directions and peak acceptance under beam refinement | `study/probe_shortfall.csv` and `study/peak_margins.csv` |
| Opposite-phase bounds and four-phase fits on P1 (Table S30) | `study/opposite_phase_bounds.csv` and `study/opposite_phase_fits.csv` |
| Paired temporal sampling on P1 (Table S31) | `study/temporal_sampling.csv` |
| Pointwise affine limits and active phases (Table S32) | `study/affine_limits.csv` and `study/affine_certificates.csv` |
| Calibration phase and counting windows (Figure 9) | `study/phase_designs.csv` and `study/window_shifts.csv` |
| Nominal stress sampling domain (Table S33) | `study/section_domains.csv` |
| Pressure centroids (Section S15.9) | `study/pressure_centroids.csv` |
| Refits after omitting calibration groups | `study/group_deletions.csv` and `study/group_summary.csv` |
| Closed variable-amplitude ring histories | `block_phases.csv`, `variable_blocks.csv` |

In the P3 table, `reported` retains both finite-record endpoints and `shift_0` closes the record at the first value. Each shift of 32 samples corresponds to 45 degrees. The periodic calculation starts a closed history at a maximum for each location. A ratio of one indicates exact agreement with the numerical reference. Span matching uses that reference and is a diagnostic only. The controlled ring blocks use their own parameters and do not represent operating data. The [pooled regression guide](Additional_Analyses/study/README.md) gives the feature definitions, grouping and evaluation paths.

## Mapping results to the article

The enumerated family supplies Figure 2. The six-port and beam solutions supply Figures 3 and 7. The paired equal-norm experiment supplies Figure 4. The default predictions and stress reconstructions supply Figures 5 and 6. The finite P3 rows in P3_cycles.csv and pooled_comparison.csv supply the peak ratios in Table 1. The variable-amplitude graph uses block 7 and bolt 3 as its example. The 40-layer P1 beam comparisons keep the predicted histories fixed at each sampling rate. The opposite-phase bound uses second-cycle force pairs. The four-phase fits use the first cycle and are evaluated on the second cycle of the same load path. Technical details for the grouped refits and angular grids appear in the pooled regression guide.

For Figure S19(f), apply the inner-radius maps in `Mathematical_Models/Data/Derived/Default_Connection/prediction_arrays.mat` to the last frame of each loading step in the P1 histories listed in `Mechanical_Models/Protocol/prestress_geometry_inputs.json`. Use the three load columns N_N, Mx_Nmm/350 and My_Nmm/350 with `predict_default_response_models`. Add the difference between the case and uniform locked forces to each predicted bolt history for the updated baseline. The first row of each path table gives the forces at zero external load. Normalize the root-mean-square error across all 129 endpoints and eight bolts by 34,000 N. A constant shift of each prediction preserves its rainflow ranges.

## Figures

The separate Figures directory supplied with the article contains the editable PowerPoint diagrams and MATLAB figure files alongside their vector exports. The native MATLAB objects include the plotted coordinates. The following commands regenerate Figures 8 and 9 in the analysis directory from the P3, pooled regression and phase tables.

```matlab
a = fullfile(pwd,'Additional_Analyses');
addpath(a)
Figure_8(a)
Figure_9(a)
```
