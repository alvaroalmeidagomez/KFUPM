TWO-DIMENSIONAL ELASTICITY: TRAINING AND VALIDATION
=================================================
MATLAB R2017b; Optimization Toolbox (quadprog).
Keep both .m files together and run run_elasticity_square_validation.
Enter the number of vertices (default 300, minimum 40).

Configuration
- Unit square [0,1]^2, Delaunay triangles, approximately 20% boundary nodes.
- Dirichlet y=0; Neumann on remaining three sides, excluding Dirichlet nodes.
- Plane strain, lambda=mu=1; two displacement components per vertex.
- 120 unnormalized polynomial fields, amplitude factors log-uniform 1e-3 to 1e3.
- 100 training fields and 20 independent test fields.
- Nested training sizes m=50,100; noise 0%,5%,10%; three independent
  realizations per positive level, shared across nested sizes and scaled levels.
- Noise is applied only to training displacements; fixed seed 42.
- Nonnegative domain area weights sum to 1; Neumann length weights sum to 3.
- Uniform references: 1/N and 3/nA, respectively.
- Effective normals are edge-length-weighted at Neumann vertices.

Method and outputs
The inverse problem minimizes mean squared equilibrium residuals. The forward
problem uses recovered weights and a minimum-norm solution. MAE is mean nodal
Euclidean error; RMSE is root mean squared nodal Euclidean error; relative L2
percent is averaged over 20 test fields and then over noise realizations.
Larger polynomial fields have greater influence in the unweighted objective.

Results directory: square_validation_results_statistics_m50_m100/
Four figures are generated; all numerical diagnostics are retained:
figure1_weights.png: mesh and noise-free weights for m=50,100.
figure2_test_error.png: MAE and mean relative L2 percent.
figure3_uniform_weight_mse.png: MSE versus uniform references.
figure4_combined_statistics.png: domain area statistics (top row) and
Neumann boundary length statistics (bottom row). Each row contains the cell
complex, mean and population variance for the cumulative group [50,100].

CSV outputs: cell_complex_information, polynomial_magnitudes, summary,
noise_free_test_cases, noise_free_test_cases_relative, noise_free_weights,
uniform_weight_mse, uniform_weights, volume_weight_statistics,
area_weight_statistics, volume_weight_statistics_by_repeat,
area_weight_statistics_by_repeat, all_test_cases, vertex_variance_across_m,
all_recovered_weights, noise_free_cumulative_vertex_statistics,
noise_free_cumulative_summary, noise_free_consecutive_changes,
noise_free_volume_statistics, noise_free_area_statistics,
noise_free_peak_variance. results.mat stores experimental data and diagnostics.
Legacy filenames and table labels Volume and Area are retained for compatibility:
Volume means domain area and Area means Neumann boundary length in 2D.
Six configurations; 14 distinct reconstructions in total. Zero-noise copies
in the full arrays are not independent experiments. Spatial statistics tables
contain six summary rows and 14 individual rows per weight type.
Population variance across m is computed within each repeat and noise level;
normalized variance divides by the squared uniform reference. Consecutive
changes use m=100 as the final reference. Uniform weights and m=100 are not truth.
No exact reference weights are prescribed; variance is not proof of stability.
MATLAB execution and rendering have not been verified.

GRAPHICS AND DIAGNOSTICS
All numerical tables and results.mat are saved before plotting. Figures use
1000 x 680 pixel windows, explicit axes for spatial plots, and 300 DPI PNG
and editable FIG exports. Graphics failures are reported in graphics_errors.txt.
To regenerate figures without solving again, run
elasticity_square_validation('replot'). Old separate figure files from previous
runs are not automatically deleted. MATLAB execution has not been verified.

Only two MATLAB files are required: elasticity_square_validation.m and
run_elasticity_square_validation.m. All plotting helpers are local functions.

ADDITIONAL DIAGNOSTICS
solver_diagnostics.csv: 14 independent reconstructions; effective spectral
conditions of R/scale+H'*H and positive stiffness spectrum, not constrained
QP condition numbers; augmented nullity uses relative threshold 1e-10.
prediction_distribution.csv: per-reconstruction distribution over 20 tests.
noise_sensitivity.csv: changes relative to noise-free weights at the same m.
training_size_sensitivity.csv: paired changes from m=50 to m=100.
diagnostic_summary.csv: six configurations, errors, sensitivity, feasibility.
All five tables also stored in results.mat. Duplicate zero-noise rows are
excluded from all_test_cases.csv and all_recovered_weights.csv.
Replot rejects saved results with different training sizes.
Static review only; MATLAB and Octave unavailable for execution.

TRAINING INFORMATION AND PAIRED VALIDATION
training_information.csv: polynomial-space dimension, numerical ranks of
coefficients and displacements, displacement norm range, energy share of
the largest 10 percent of training fields and energy effective sample size
(sum energy)^2/sum squared energy. Energy is squared displacement L2 norm,
not exact influence on the inverse objective. Random fields need not be
linearly independent; the polynomial space has dimension 26.
paired_prediction.csv: seven paired comparisons of m=50 versus m=100,
using identical test fields and matched noise realizations. Negative change
in percentage points means improvement. Both tables are saved in results.mat.

ADDITIONAL AUDIT TABLES
noise_audit.csv: 14 rows, actual relative noise range and absolute RMS
perturbation across training fields.
objective_comparison.csv: 14 rows, recovered and feasible uniform equilibrium
residual RMS on the same training data; ratio in percent.
uniform_relative_deviation.csv: 28 rows, relative L1 and L2 deviations from
uniform weights, mean absolute deviation and near-zero weight count (threshold
1e-8 times uniform weight). These are deviations, not errors against truth.
All three tables are saved in results.mat. Rank-deficient forward systems
produce a warning and retain the minimum-norm solution.
