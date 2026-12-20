# Mechanical models and numerical response data

This module recomputes the mechanical quantities from the supplied finite-element endpoint tables. Its MATLAB entry processes the supplied response tables. Complete input decks and separate Python tools support fresh finite-element replay.

## Start

Select this module as the current directory in MATLAB R2024b with Signal Processing Toolbox. Select a new output directory for every run. The entry resolves all inputs relative to its own location and restores the caller's MATLAB path.

```matlab
work = tempname;
result = run_mechanical_study('status', fullfile(work,'status'));
result = run_mechanical_study('all', fullfile(work,'mechanics'));
```

The default action is `status`. Every action checks the supplied input and source SHA256 identities before computing. The output directory receives numerical CSV files and a MAT file containing the calculation parameters and returned results.

| Action | Raw inputs | Recomputed quantities |
| --- | --- | --- |
| `local` | 48 signed nodal fields and beam-section tables | 24 native-grid opening fields, 144 weighted basis projections, four six-port compliance matrices, eight two-gain output projections and individual column residuals |
| `beam_sampling` | Four two-cycle paths with 12 or 24 elements per beam | Fixed original material coordinates, both traces at shared nodes, native integration-point domains, per-bolt and connection range and power sums, angular sampling and force-average definitions |
| `stretch` | Signed nodal displacements, pretension control displacement and section forces | 384 segment responses, initial-length and logarithmic estimates, explicit pretension-cut adjustment, eleven-segment and twelve-segment averages |
| `native_stress` | Native circular-section S11, SF and SM at identical integration points | 384 material-point stress comparisons, 24 known-load beam checks and alternative sign or axis mappings |
| `diagnostics` | Paired enhanced probes and complete energy histories | Six transfer-column changes, independent cross-refinement, amplitude changes, force-balance and energy bookkeeping |
| `formulation` | 38 additional probes, nine locked references and native contact tables | Reduced-integration, incompatible-mode and enhanced controls, direct-contact control, energy curvatures, pressure-support comparison and outer-port conditioning |
| `enhanced_reference` | Two matched 65-endpoint first-cycle histories | Six output-specific mesh comparisons at the same 96 original material sections |
| `prestress_geometry` | Original default-configuration input and force tables | Uniform, 15% circumferential pretension and combined 45 mm plate/110 mm beam controls, local operators and actual P1 power sums |
| `all` | All inputs above | All modules |

Raw contains archived finite-element response tables and model-coordinate maps. Derived contains scientific output tables. Protocol contains physical definitions and input identities. The two tables in `Derived/Retained_Log_Values` give the per-segment and per-bolt logarithmic stretch calculations.

## Physical model and units

Two 35 mm annular plates have inner and outer radii 280 and 420 mm. Eight circular beam bolts lie on radius 350 mm. Each beam has radius 10 mm and length 90 mm, with twelve equally spaced original elements. The plate and bolt elastic moduli are 210000 and 206000 MPa, respectively, and both Poisson ratios are 0.3. Nominal pretension is 34000 N per bolt. The lower inner-cylinder translations are fixed. Rigid washer constraints connect the bolt seats to nearby plate nodes. The plate interface uses frictionless hard contact. The finite-element formulation includes geometric nonlinearity and separate seating, pretension and locked steps.

Lengths are in mm, forces in N, moments and energies in N mm, and stresses in MPa. The generalized input is `(N, Mx/R, My/R)`, with `R = 350 mm`. Positive N acts in the positive global z direction on the upper flange. Positive SF1 denotes beam tension. Distributed nodal-force maps satisfy the specified axial-force and moment resultants. The six-port displacement outputs use the transpose of those same maps, preserving work conjugacy in the reference-coordinate definition.

Names `ray40` and `ray80` denote transverse O-grid ray layers, not thickness layers. Both use twelve sector-side divisions and six layers through each plate. `cross_refinement` retains 40 ray layers while using sixteen sector-side divisions and eight thickness layers. The original and refined beam sampling meshes retain the same seats and pretension element. The 24-element mesh subdivides each end segment into three, keeps the two central segments unchanged and subdivides the other eight original segments into two.

## Output definitions

The local bolt-force target is the equal-weight mean of the twelve original section forces. A 24-element arithmetic mean is recorded as a separate diagnostic and never replaces that target. Fixed-coordinate reconstruction uses NFORCSO1, NFORCSO4 and NFORCSO5 at the two ends of the containing element. Both ends share the positive-section convention. Linear interpolation remains within that element. At a shared node, the lower-z trace is the primary value and the upper-z trace is retained separately. The componentwise continuity check is `1e-4 MPa + 0.001*max(abs(lower),abs(upper))`.

The separate known-load beam calculation reports all 24 SF1/SM1/SM2 midpoint comparisons as passing. Three finite-rotation cases fail the full six-component comparison because shear and torsion differ, and those componentwise results are retained.

The circular-section nominal stress is `SF1/A + (SM1*sin(theta)-SM2*cos(theta))/Z`, where `A = pi*100 mm^2` and `Z = pi*1000/4 mm^3`. Angles identify fixed material positions from the first section direction toward the second. Rainflow counting is performed independently at each fixed material point before taking the maximum over section locations, circumference positions and bolts. The dimensionless power sums use the common stress reference 34000/A and exponents 3 and 5. These quantities describe nominal smooth-beam stress demands.

Native integration-point maxima and fixed-coordinate maxima use different spatial sampling sets and are reported separately. All supplied full beam-comparison paths contain 129 endpoints over two cycles. The enhanced 40/80 comparison contains the same 65 endpoints of the first prescribed cycle. The initialization from Lock is excluded from counting. Its six 5% checks concern the worst per-bolt force range, the worst per-bolt fixed-point stress range, and the connection maximum demands at exponents 3 and 5 for both outputs. The common 96 original section coordinates and 128 material angles are retained. This spatial comparison covers that complete first P1 cycle. The P3 sampling comparison is a separate calculation.

Opening fields are upper-minus-lower exterior vertical displacement differences, centrally differenced about Lock. Projection uses each mesh's native interface-area weights and the supplied nested radial and circumferential bases. Native-grid projection residuals measure representation error on that mesh. Each residual is evaluated on the native mesh and its own area quadrature. Two-gain residuals describe the same computed local bolt-force matrices and are distinct from finite-path prediction errors.

The outer-force identity retains the measured remainder `rho=b-(1+c)`. Here b is the sum of eight local-axial transfer coefficients and c is the derivative of assembled global vertical contact force. The reported conditioning measures are `abs(c/b)` and `(1+abs(c))/abs(b)`. The remainder includes output projection, extraction and numerical effects. Symmetrized six-port eigenvalues characterize the sampled compliance matrix.

Energy histories are supplied at their original precision. A centered energy curvature is `(E(+h)+E(-h)-2E(Lock))/h^2`. The float32 rounding bound is reported beside this difference. Artificial-energy ratios and signed curvature ratios quantify the recorded numerical response. Pressure-area weighting is distinct from assembled contact force.

The prestress and combined geometry controls use the original default coarse model. Their local probes and full P1 histories are kept distinct from the enhanced-reference family. The 15% perturbation changes pretension as `34000*(1+0.15*cos(theta))`. The geometry control changes both plate thickness and beam span, so it is a joint geometry comparison. All power sums retain the common 34000 N reference.

## Prescribed path P3

P3 has three independently solved discretizations with 65, 129 and 257 endpoints over one cycle. Every branch starts from the same locked enhanced reference with 40 transverse O-grid ray layers and uses the same loading formula, initialization and solver settings. The 257-endpoint solution is the primary path. The 65- and 129-endpoint solutions are retained for sampling comparisons. These independent-solution comparisons are distinct from selecting alternate endpoints within one computed history. The companion `Enhanced_Example` module reports the output-specific sampling and prediction measures, and its `Physical_Fields` module reproduces the contact, energy and response-closure diagnostics.

The 40-layer count refers to the in-plane O-grid rays from each bolt-hole boundary to its sector boundary. Eight layers span the local radii from 11 to 20 mm, and 32 layers extend from 20 mm to the sector boundary. The 80-layer comparison uses 16 and 64 layers in these two regions. Both configurations retain twelve divisions on each sector side and six layers through each 35 mm plate.

Three files define the 257-endpoint input.

- `Raw/Targets/prescribed_cycle_256_intervals.csv` contains the prescribed phase, physical load resultants and force-equivalent inputs.
- `Finite_Element_Inputs/enhanced_new_path_dense/enhanced_new_path_dense.inp` contains the complete restart-branch input cards.
- `Finite_Element_Inputs/enhanced_new_path_dense/input_manifest.json` records the baseline dependency, physical input definition and input identities.

## Finite-element replay

Use Python 3.9 or later for the replay tool. Input generation also uses NumPy. Abaqus 2025 Python is required for native ODB extraction. `Finite_Element_Inputs` contains the enhanced reference deck and four restart branches for training and the three P3 resolutions. `replay_inputs.py` checks input identities, dependency order and the absence of unpackaged INCLUDE files. Its default action is a dry run. A fresh ASCII working path is required. It refuses nonempty job directories.

```text
python Code/replay_inputs.py --runs Finite_Element_Inputs --work C:/fe_replay --abaqus abaqus.bat --jobs enhanced_training enhanced_new_path enhanced_new_path_refined enhanced_new_path_dense --cpus 8 --memory-mib 7168 --receipt replay_plan.json
```

The example assumes that `abaqus.bat` is on the Windows search path. An absolute launcher path can also be passed. Add `--execute` only to request actual fresh solves. The tool automatically schedules the common baseline first. Completion requires return code 0, a newly generated successful STA and a nonempty ODB. Select resources according to the available machine memory.

```text
python Code/generate_annular_inputs.py --job example_reference --folder new_inputs --ray-layers 40 --nside 12 --nz 6 --beam-scheme original12 --formulation enhanced
abaqus python Code/extract_mechanical_results.py --native-root C:/fe_replay --job enhanced_new_path --output new_extracted_results --endpoint-only --field-tables first-last
```

Input generation does not invoke the solver. The supplied physical baseline deck and a generated deck have identical mechanical cards. The generator additionally requests end resultants and compact solid Mises output. A branch can be generated from a baseline manifest and a CSV with columns `N_N,Mx_Nmm,My_Nmm`. The read-only extractor verifies ODB byte identity before and after access. The endpoint tables include axial, bending and torsional components separately.

The MATLAB data reproduction is self-contained. Replaying a solve regenerates the raw ODB and requires the licensed finite-element software. Native ODB archives are distinct from the compact table package. Prediction on P3 uses the separate `Enhanced_Example` module and its declared training and test inputs.
