THREE-DIMENSIONAL ELASTICITY: TRAINING AND VALIDATION
==================================================

Overview
--------
This program learns vertex-based volume and Neumann boundary weights
from manufactured solutions of continuous linear elasticity on the
unit cube and evaluates their predictive accuracy on unseen solutions.

Requirements and execution
--------------------------
MATLAB R2017b and Optimization Toolbox (quadprog).
Keep both MATLAB files in the same folder, set it as the current
MATLAB folder, and run:

    run_elasticity_cube_validation

Enter the total number of vertices (minimum 40, default 300).

Experimental setup
------------------
- Delaunay tetrahedral cell complex; approximately 20% boundary nodes.
- Homogeneous Dirichlet conditions on z = 0; Neumann elsewhere.
- Lame parameters: lambda = mu = 1.
- 70 manufactured polynomial displacement fields: 50 training, 20 test.
- Nested training subsets: 10, 20, 30, 40 and 50 solutions.
- Relative Gaussian displacement noise: 0% to 10%, in 1% increments.
- Five noise realizations per positive noise level; fixed random seed.

Methodology
-----------
The inverse problem minimizes the mean squared discrete equilibrium
residual with nonnegative weights, total volume 1 and Neumann area 5.
The forward problem uses the recovered weights and a minimum-norm
solution of the discrete equilibrium system. Test displacements are
compared with the analytical fields using mean nodal Euclidean error
(MAE). Noise is applied only to training displacements.

Output files (cube_validation_results_statistics/)
--------------------------------------
figure1_weights.png       Mesh and noise-free recovered weights.
figure2_test_error.png    Test MAE (top) and mean relative L2 error over 20 tests (bottom).
summary.csv              Errors and numerical diagnostics.
noise_free_test_cases.csv Individual test errors without noise.
noise_free_weights.csv   Recovered volume and boundary weights.
results.mat              MATLAB workspace and experimental data.

Remarks
-------
No exact reference weights are prescribed. Noise-free prediction errors
may remain because of discretization. At edges and corners, tractions
use a fixed face-area-weighted effective normal. The manufactured
solutions are generated independently of the discrete forward solver.
MATLAB R2017b execution has not yet been verified.

UNIFORM WEIGHT COMPARISON
Figure 1 labels the red Dirichlet vertices (z = 0).
Uniform reference weights are V = 1/N and A = 5/nA on Neumann vertices, zero elsewhere.
The mean squared differences are computed separately over all volume vertices and admissible Neumann vertices, then averaged over noise repetitions. These are deviations from a reference, not errors against exact physical weights.
Additional outputs:
  figure3_uniform_weight_mse.png: both MSE heatmaps.
  uniform_weight_mse.csv: MSE and standard deviations for all 55 configurations.
  uniform_weights.csv: uniform reference weights at every vertex.

ADDITIONAL OUTPUTS
Mean relative displacement error (%) = mean(100*norm(pred_j-U_j,2)/norm(U_j,2))
over the 20 test fields for each repeat, then averaged over repeats.
Each test field has equal importance.
Relative weight deviation (%) = 100*norm(w-w_uniform,2)/norm(w_uniform,2),
computed separately for volume and Neumann area weights, then averaged.
Uniform weights are references, not ground truth.
Vertexwise variance uses the population variance across m=10,20,30,40,50
within each repeat and noise level, averaged over repeats. Normalized variance
divides by the squared uniform reference weight. This is dimensionless.
Area variance is defined only on Neumann vertices. Variance is not a proof
of inverse stability; it measures sensitivity to the selected training sizes.
The relative weight deviation figure is removed.
Five figures are generated. All-noise variance and RMSE remain in numerical tables.
all_test_cases.csv: per-case MAE, RMSE and relative L2 for all runs.
noise_free_test_cases_relative.csv: per-case relative errors without noise.
vertex_variance_across_m.csv: absolute and normalized vertex variance.
all_recovered_weights.csv: all weights and nodal deviations from uniform.
summary.csv also includes mean relative error and repeat SD.
Zero-noise repetitions are identical copies, not independent experiments.
No MATLAB execution was performed for this revision.

Use a fresh results directory or remove old figures manually before rerunning.

NOISE-FREE CUMULATIVE STATISTICS
For each vertex, use the recovered weights at m=10,20; then 10,20,30;
then 10,20,30,40; and finally 10,20,30,40,50. These are nested training
sizes on the same fixed mesh, not different vertex counts.
Mean = sum(w)/k; population variance = sum((w-mean).^2)/k.
Only the first zero-noise repeat is used (other repeats are copies).
Volume and area are treated separately; area uses Neumann vertices only.
Normalized variance divides by the squared uniform reference.
figure4_volume_statistics.png: mesh and two rows of volume mean/variance.
figure5_area_statistics.png: mesh and two rows of Neumann area mean/variance.
Both figures use four groups and a shared color scale within each row.
noise_free_cumulative_vertex_statistics.csv: per-vertex mean, variance, SD
and normalized variance for every group.
noise_free_cumulative_summary.csv: spatial summaries for each group/type,
including total mean weights, spatial mean and maximum variance.
results.mat includes all cumulative arrays and both tables.
The statistics describe variation across nested reconstructions, not
independent samples or a proof of convergence or stability.
MATLAB execution has not been verified.

ADDITIONAL NOISE-FREE DIAGNOSTICS
noise_free_volume_statistics.csv and noise_free_area_statistics.csv:
separate vertexwise cumulative statistics by weight type.
noise_free_consecutive_changes.csv: absolute and relative L2 changes between
consecutive training sizes, mean and maximum absolute nodal changes,
distance to the m=50 reconstruction and cumulative mean deviation from
uniform weights. Relative consecutive changes use the previous weight
vector as denominator. The m=50 reconstruction is a reference, not truth.
noise_free_peak_variance.csv: vertex ID and maximum variance per group/type
(first vertex in case of a tie). Both new diagnostic tables are in results.mat.
Five figures are generated; remove obsolete PNGs from previous runs manually.
Layout was revised with explicit axes and heading positions; MATLAB rendering
and execution have not been verified.

SPATIAL WEIGHT STATISTICS AGAINST UNIFORM REFERENCES
---------------------------------------------------
volume_weight_statistics.csv and area_weight_statistics.csv: 55 rows each,
one per training size and noise level. Recovered mean, population variance,
population SD, minimum, maximum and sum are calculated within each spatial
distribution and then averaged over the five noise realizations (one at zero
noise). Thus RecoveredMin and RecoveredMax are averages of spatial extrema,
not extrema over all realizations. Uniform statistics appear alongside.
volume_weight_statistics_by_repeat.csv and area_weight_statistics_by_repeat.csv:
255 rows each, with the same statistics for each individual reconstruction.
Area statistics include Neumann vertices only. Uniform weights are references,
not exact solutions. The original MSE figure and other numerical diagnostics
are retained. All four new tables are saved in results.mat.
The new output directory avoids stale figures from previous versions.
MATLAB execution was not performed for this revision.

UNNORMALIZED POLYNOMIAL FIELDS
------------------------------
Each coefficient matrix is amplitude(s)*randn(nm,3), with independent
log-uniform amplitude factors between 1e-3 and 1e3. No displacement
normalization is applied. Body forces and tractions are derived from
the same coefficients. Relative noise remains unchanged. The unweighted
least-squares objective gives larger fields greater influence.
polynomial_magnitudes.csv reports factors, coefficient maxima, nodal
maxima and displacement L2 norms for all 70 fields. These are also
saved in results.mat. MATLAB execution has not been verified.
