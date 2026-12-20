# Enhanced flange field diagnostics

This module reproduces contact-output, response-closure and energy diagnostics for the enhanced annular connection. The solid model uses 40 transverse O-grid layers, twelve sector-side divisions and six layers through each 35 mm plate. Eight circular beam bolts have a 10 mm radius, 90 mm seat separation and 34 kN pretension. All loads act through the inner loading radius.

Run `result = run_field_diagnostics('all', output_directory)` in MATLAB R2024b. The output directory must be new or empty. The `status` action verifies every input identity and reports available coverage. The module contains no solver calls and writes only to the requested output directory.

`Raw/contact_geometry.csv` contains the original upper-interface node coordinates and tributary areas. `Raw/local_contact_fields.mat` contains the locked state followed by axial negative and positive probes, first-moment negative and positive probes, and second-moment negative and positive probes. Each probe has a 400 N equivalent amplitude. Moment amplitudes are 140,000 N mm for the 350 mm reference radius. Both contact fields use the same 15,640 selected nodes of the same interface.

The path MAT files contain the actual nodal CPRESS and COPEN, prescribed inputs, eight mean bolt forces and all 96 SF1, SM1 and SM2 section records. Rows identify successive prescribed endpoints. Section columns follow `Raw/beam_coordinates.csv`. The original twelve positions on each bolt are retained, from -41.25 mm to 41.25 mm in 7.5 mm intervals. Initial and final path inputs coincide. Their computed responses are retained without imposed closure or detrending.

Pressure support uses CPRESS greater than 0.0001 MPa and initial tributary-area weights. COPEN is reported separately as a nodal output field. The area-weighted support difference compares each endpoint with the locked state. Pressure and gap descriptors quantify the recorded state coverage. Their overlapping nodal supports do not define an exclusive closed/open partition.

Circular-section nominal stress is `SF1/A + SM1*sin(theta)/Z - SM2*cos(theta)/Z`, with `A = pi*100 mm^2` and `Z = pi*250 mm^3`. The 128 angles identify fixed material locations from the first section direction toward the second. The closure diagnostic compares stress at each identical section and material angle, then reports maxima. It does not perform fatigue counting or modify the recorded histories.

Endpoint diagnostics retain global equilibrium residuals and the extracted stress summaries. Energy tables retain every saved history point. The energy identity is `ETOTAL = ALLIE + ALLFD + ALLCCE + ALLCCSD - ALLWK - ALLCCDW`. Artificial-to-strain energy uses `abs(ALLAE)/abs(ALLSE)`. The 345 MPa material reference is descriptive. The finite element material is elastic.

Three independently solved paths contain 65, 129 and 257 endpoints over the same prescribed cycle. The 257-endpoint solution is the primary path. The 65- and 129-endpoint solutions remain available for the sampling comparisons. A comparison of independently solved paths is distinct from decimating one recorded history. The companion enhanced prediction module reports the component-specific sampling and prediction results. The present diagnostics reproduce the recorded physical fields and response closure.

All public arrays use semantic dataset names. `input_manifest.json` records the identities of the supplied scientific inputs. The raw tables use the solver output codes listed above.
