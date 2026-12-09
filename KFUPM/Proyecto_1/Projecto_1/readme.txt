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