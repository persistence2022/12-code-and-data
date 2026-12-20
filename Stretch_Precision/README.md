# Logarithmic stretch at the pretension cut

From the directory containing Mechanical_Models, run the command below with Python 3.10 or later and its standard library. Choose a new output directory.

```
python Stretch_Precision/segment_precision.py new_stretch_results
```

The script uses eight axial probe branches at ±400 N on two meshes and two loading radii. Raw/Log_Stretch/segment_chords.csv supplies connectivity and the two SF1 values. Raw/Geometry supplies the cut node identities. Raw/Probes supplies the locked control displacement. The adjustment acts along the positive axial direction on segment six. The opposite sign is a comparison.

The two node sources represent the same finite element endpoints with different numbers of decimal places. The retained series uses Raw/Log_Stretch/retained_beam_nodes.csv. The probe series uses the complete nodal exports in Raw/Probes. Decimal arithmetic acts on the recorded digits.

The Derived directory contains the following quantities.

* segment_estimates.csv and bolt_estimates.csv give the 384 segment and 32 twelve-section comparisons for Fig. S11 and Table S4. Chords and logarithms use 60 decimal digits. Section forces, axial rigidity, final secants and means use binary64 arithmetic. SF1 and all estimates are secants in N/N. Columns ending in error_pct report absolute errors relative to the magnitude of the corresponding SF1 secant, in percent. The eleven-section mean excludes the cut and is compared with the original twelve-section mean.
* stretch_precision.csv reports the maximum absolute relative errors by domain. The 75-digit calculations use decimal arithmetic throughout, first with retained beam nodes and then with the full probe exports. The binary64 rows read the MATLAB estimates in Mechanical_Models/Derived/Computed/Log_Stretch. Relative errors refer to the same location and aggregation for each comparison.
