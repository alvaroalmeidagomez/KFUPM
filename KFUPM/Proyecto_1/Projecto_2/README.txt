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

Output files (cube_validation_results/)
--------------------------------------
figure1_weights.png       Mesh and noise-free recovered weights.
figure2_test_error.png    Test MAE versus sample size and noise.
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
