# Symmetry-pooled regression on the enhanced connection

## Scope

The pooled models share the 27 distinct inner-radius calibration states. Only calibration responses enter basis selection and coefficient estimation. The prescribed P3 and P1 histories were available during model development. The calculations use stored section forces and moments.

## Reproduction

Use Python 3.10 or later and NumPy. Retain the parent folder containing P3_cycles.py, section_response.py and ring_design.py. From the Data and Code folder, run

    python -B Additional_Analyses/study/pooled_model.py .

Alternatively, pass the absolute path of Data and Code as the sole argument when calling the script by its absolute path. The script writes the tables beside the script and the numerical arrays in histories. The history tables will replace the corresponding files in that directory. Inputs are read from the unmodified research modules.

## Inputs and model

Load states 1 through 27 come from Enhanced_Example/Data/Raw/Training. The three repeat controls are excluded. Every state contributes all eight bolts. The regression shares its coefficients across the eight azimuths.

The three scaled inputs are n = N / F0, x = (Mx sin(phi) - My cos(phi)) / (R F0), and z = (Mx cos(phi) + My sin(phi)) / (R F0). Here phi is the initial bolt azimuth, F0 = 100 kN and R = 350 mm. Write u = n + 2 x and h(a) = max(u - a, 0). The even predictors use 1, n, x, n^2, nx, x^2 and z^2 plus the squared hinges h(a)^2 at 0, 0.5, 1 and 1.5 and the term z^2 h(0). The odd predictors use z, zn, zx and z h(0). The knots are dimensionless load indices chosen at the normalized axial grid spacing. They have no fitted interpretation as opening loads. The pooled quadratic control drops all hinge terms.

The even outputs are the mean bolt force, axial normal stress and local cosine coefficient, with the latter two evaluated separately at each of twelve sections. The local sine coefficient is odd. For global material angle theta, the two coefficients multiply cos(theta - phi) and sin(theta - phi). Their global-frame reconstruction is checked in the code. The coefficients are shared across bolts. Unweighted ordinary least squares uses 216 bolt rows. Those rows represent only 27 loading states.

## Exploratory selection

Calibration-only inspection considered quadratic backgrounds with one or several hinges in the local load index. The diagnostic groups all eight bolts and all states with the same N and sqrt(Mx^2 + My^2) in one fold. All observations from one of the nine groups are omitted together for each refit. Each bolt row has equal weight in the pooled root-mean-square error. Scores in training_screen.csv compare the mean force and the local bending coefficients of the uppermost original section (section 12). The choice balanced the force and stress diagnostics without a preregistered optimization rule. It favored the multi-knot even basis, which gave the smallest screened cosine error (0.454 MPa) and a mean-force error of 193 N. The lowest force error alone was 150 N. The selected odd basis gave the smallest screened sine error (0.238 MPa). The basis definitions were retained for all sections. Both grouped tables describe internal diagnostics following selection.

In training_screen.csv, L contains 1, n, x and z^2. Q is the seven-term even quadratic and T contains z, zn and zx. For a single knot a, h denotes h(a), h2 its square and h3 its cube. The terms z2h, nh2 and uh2 denote z^2 h(a), n h(a)^2 and u h(a)^2. The suffix multi adds all four squared hinges and z^2 h(0). In the odd screen, cubic adds zn^2, znx, zx^2 and z^3, z_positive_u denotes z h(0), znx denotes z n x and z3 denotes z^3. The screened representations include some algebraically equivalent spans.

## Outputs

- grouped_diagnostic.csv reports the two fixed pooled models. Stress root-mean-square error uses the exact mean of squared section errors over uniformly spaced angles. This is the squared axial error plus one half of the sum of the two squared bending coefficient errors, averaged over sections and loads before taking the square root.
- pooled_comparison.csv reports 96 rows. These cover four models, three path and mesh combinations, mean force or nominal stress, two counting conventions and two exponents. P3_40 is the 257-endpoint cycle. P1_40 and P1_80 use the same 65 first-cycle inputs and model predictions with different reference solutions from Mechanical_Models/Raw/Enhanced_Reference. No mesh-specific recalibration was performed. The comparisons are correlated.
- The finite window includes both recorded endpoints. The repeating window discards the final phase, starts each material history at its maximum and closes the block. This processing assumes repetition of the recorded signal without another mechanical solve.
- Relative errors and regrets are fractions. Range floors are 100 N and 100 N divided by the circular area in square millimetres. Fixed-location indices start at one and increase by angle first, then section and bolt. The peak ratio compares separately maximized unscaled predictions and references. The joint rule requires worst range error and location regret no greater than 0.05 and a peak ratio in [0.90, 1.10].
- The ten headerless files in histories use rows in path order. Files ending in inputs contain N, Mx/R and My/R in newtons. Other files store eight mean forces in newtons followed by three blocks of 96 coefficients in MPa (F/A, M1/Z, M2/Z), with sections varying fastest within each bolt. The same P1 predictions are used for both meshes.
- The script checks response rotation, section-to-bolt averaging, training design rank and the agreement of the global quadratic and trilinear P3 predictions with their archived arrays. Last-place differences can depend on linear algebra libraries.

## Consecutive cycles, angular resolution and calibration groups

Run the following command from the Data and Code directory with Python 3.10 or later and NumPy.

    python -B Additional_Analyses/study/path_sensitivity.py .

The script reads the archived load and section arrays, refits the fixed pooled hinge basis and writes four CSV files beside the script. It requires the modules used by pooled_model.py. Each run replaces the corresponding tables.

### Consecutive P1 cycles

For the 40-layer inner-radius P1 branch, consecutive_cycles.csv contains 36 rows. Each row describes a finite record with either 65 endpoints for cycle 1 or 2 or 129 endpoints for both cycles. The two separate records share endpoint 65. The full record counts this endpoint once. The same fitted model applies at each repeated load. The reference uses both cycles of the solved trajectory in Mechanical_Models/Raw/Beam_Sampling.

At every step, linear interpolation of the initial-coordinate end resultants NFORCSO1, NFORCSO4 and NFORCSO5 recovers the section force and moments at 12 fixed axial positions per bolt, from −41.25 to 41.25 mm at 7.5 mm spacing. The 12-element mesh samples those positions at element midpoints. For the 24-element mesh, lower and upper identify the adjacent element used at a shared node. They coincide for sections inside a single element. The mean force assigns equal weights to the 12 common sections. Each nominal stress history is evaluated at one of 128 initial material angles. The indices and decision thresholds are those used in pooled_comparison.csv.

The 36 rows of angular_sensitivity.csv give fifth-power nominal stress peaks at 128, 256, 512 and 1024 uniformly spaced angles per section. These nested grids all begin at zero. Each row gives the reference and predicted peak values, their ratio, the selected bolt and section, the material angles in degrees, and the peak-tolerance decision. Each angular maximum is evaluated after counting the individual histories.

### Calibration group deletion

The 108 rows of group_deletions.csv describe all nine group deletions for three reference paths and meshes, two outputs and two exponents. Groups are ordered first by axial force (0, 50, 100 kN), then by moment magnitude (0, 16.8, 16.8√2 kN m). Each refit omits all bolt rows from either one zero-moment state or four states with the same nonzero moment magnitude. The feature families and knots are fixed across refits. The condition numbers use the singular values of the unwhitened design matrices with the dimensionless inputs defined above. Each refit supplies one prediction for P3 and one for the first cycle of P1. Both P1 meshes share that prediction.

The 12 rows of group_summary.csv give the minimum and maximum peak ratios and their deletion groups, the minimum and maximum worst range error, the largest location regret and counts of the nine fits satisfying each decision criterion. The counts describe sensitivity to subsets of the same calibration grid. All decisions use unrounded values.

## Calibration directions and peak acceptance

After the angular calculations, run the following command from the Data and Code folder.

    python -B Additional_Analyses/study/decision_rules.py .

The script uses NumPy. The loads in each column have coordinates N, Mx/R and My/R in kN with R = 0.35 m. For P1 and P2 it evaluates the prescribed two periods at 129 endpoints. P3 uses the 257 load vectors in Enhanced_Example/Data/Derived/Results/path_inputs.csv, converted from N to kN.

The nine rows of probe_shortfall.csv combine three paths with three initial sets of calibration directions. The initial set is empty, axial only or the two P1 load differences at phases π/2 and π relative to zero. For the last set the corresponding zero-based columns are 16 and 32 relative to column 0. The four ranks refer to the full loads, the loads relative to the initial sample, the initial calibration matrix and the concatenation of the initial calibration matrix with the relative loads. NumPy uses its default singular-value tolerance. The last two columns give the minimum number of additional independent directions for freely combined loads and for additional probes restricted to individual coordinate axes. The latter count follows from enumerating coordinate subsets. These counts assume exact increments, a fixed unrestricted linear map and observable target channels. A pair of opposite load increments along the same direction counts once.

The twelve rows of peak_margins.csv pair the 12-element reference in angular_sensitivity.csv with both 24-element traces at the same material sections, counting window, angular resolution and range exponent. Each row holds the prediction fixed. D12 and D24 are reference peaks. R12 and R24 divide the prediction by the respective reference. The signed change delta_lower_pct is 100 times (D12 − D24_lower)/D24_lower. The permissible interval in percent extends from 100 times (0.90/R12 − 1) to 100 times (1.10/R12 − 1). The minimum acceptable prediction is 0.90 times the largest reference peak and the maximum is 1.10 times the smallest. The final indicator is one if the prediction lies within both limits. The interval describes the sampled references only.

## Opposite phases and temporal sampling

Run the following commands from the Data and Code directory with Python 3.10 or later and NumPy. An optional second argument after the data root selects a separate output directory for each program.

    python -B Additional_Analyses/study/opposite_phase.py .
    python -B Additional_Analyses/study/temporal_sampling.py .

The input files are the two endpoint_bolt_endforces.csv tables in Mechanical_Models/Raw/Beam_Sampling. Both programs extract section resultants at the same 12 axial coordinates per bolt. The 12-element mesh uses midpoint values. The 24-element mesh supplies lower and upper traces at shared nodes. The two traces describe the same mesh. Each inner P1 cycle has 64 intervals. The 32-interval records retain every second sample of the same solution, including both ends. For finite records we count residual half cycles.

Table S30 uses the 12-element, 64-interval rows of opposite_phase_bounds.csv. Pair means use opposite phases in the second cycle, dropping the last sample at the repeated phase. Force errors are in newtons. Divide the lower bound by the full second-cycle force span for the dimensionless fraction bound_over_span. The phase of each extreme refers to the first point of its pair. The quadrature bound uses only the pairs starting at 0 and 90 degrees. The smallest and largest fit errors are extrema over starting phases of the maximum pointwise absolute error. In opposite_phase_fits.csv each start angle selects four phases of the first cycle for the affine fit. The counting window is always the entire second cycle. The two cycles are successive parts of one loading history.

Table S31 uses the fifth-power fixed-point nominal stress rows in temporal_sampling.csv. The hinge coefficients are estimated once from all 27 states. The same coefficients predict both cycles. The reference and prediction are subsampled together before counting at 128 angles per section. The two-cycle record contains the common endpoint once. Each ratio divides the largest predicted demand by the largest reference demand. The peaks may occur at different locations. Relative errors and location regret are fractions. The worst index and the two associated stress spans refer to the point with the largest relative span error.
