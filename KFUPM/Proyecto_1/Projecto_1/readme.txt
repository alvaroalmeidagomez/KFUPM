================================================================
INVERSE PROBLEM IN DISCRETE ELASTICITY
================================================================
King Fahd University of Petroleum and Minerals (KFUPM)
IRC for Industrial Nuclear Energy
Dhahran, Saudi Arabia

PURPOSE
----------------------------------------------------------------
Recover volume and Neumann boundary weights from two displacement
fields using constrained convex quadratic optimization.

NUMERICAL EXPERIMENTS
----------------------------------------------------------------
1. Forward problem: Compute the displacement fields for geometric
   and radial weights under two body forces:

       f1 = [0; -0.05],    f2 = [0.05; 0].

2. Inverse problem: Recover one common set of weights from both
   displacement fields for each model separately, minimizing the
   mean squared equilibrium residual. Test noise levels of
   0, 0.1, 1, 5, and 10% and evaluate recovery and uniqueness.

3. New body force: Study the response of the noise-free recovered
   models under f_new = [-0.01; -0.01]. This force is not used
   in the inverse problem.

HOW TO RUN
----------------------------------------------------------------
Place elasticity_unit_disk.m and run_elasticity_unit_disk.m in
the same folder. Run run_elasticity_unit_disk in MATLAB and enter
the number of vertices (default: 160; paper: 500).

MATLAB R2017b or later and Optimization Toolbox are required.
================================================================
ADDITIONAL OUTPUTS
All relative errors in tables, CSV files, results.mat and figures are
expressed in percent (100 times the corresponding ratio).
Relative-error field and column names end in Percent.
Weight errors use Euclidean norms; displacement errors use Frobenius norms.
Per-load equilibrium residuals are normalized by the corresponding free-node
load norm (zero prescribed displacement). Zero denominators return NaN.
Mean relative displacement error is the arithmetic mean over the two loads.
New-force prediction uses the original weights of each model as reference.
Cross-model new-force difference uses the geometric displacement as reference.
New versus original force differences use the original-force displacement.
The runner exports seven CSV tables and results.mat in the current folder.

FIGURE 3
----------------------------------------------------------------
For zero noise, the two rows show the geometric and radial models.
The three columns show recovered volume weights, pointwise absolute
errors abs(V_recovered - V), and pointwise relative errors
100*abs(V_recovered - V)./abs(V), in percent. Zero reference
weights give NaN. Each column uses common color limits for both models.
Error panel titles report the corresponding global Euclidean errors
(norm of the difference, or 100 times that norm divided by norm(V)).
