========================================================================
INVERSE PROBLEM IN DISCRETE ELASTICITY
========================================================================

King Fahd University of Petroleum and Minerals (KFUPM)
IRC for Industrial Nuclear Energy
Dhahran, Saudi Arabia

========================================================================
PURPOSE
========================================================================
The main goal is to recover the volume and Neumann boundary weights
of a discrete elastic model from displacement data. The inverse
problem is formulated as a constrained convex quadratic optimization
problem with nonnegative weights and fixed total measures.

========================================================================
NUMERICAL EXPERIMENTS
========================================================================
1. Forward problem: Generate displacement data on the unit disk
   using geometric and radial volume weights.
2. Inverse problem: Recover the weights from displacement data
   with different noise levels and evaluate the reconstruction
   errors and the numerical condition for uniqueness.
3. New body force: Use the weights recovered from noise-free data
   to study the mechanical response under f_new = [-0.01; -0.01],
   keeping the original boundary conditions.

========================================================================
HOW TO RUN
========================================================================
Place run_elasticity.m and elasticity_unit_disk.m in the same folder.
Run run_elasticity in MATLAB and enter the total number of vertices.
The code is intended for MATLAB R2017b or later.

========================================================================
REQUIRED TOOLBOX
========================================================================
MATLAB Optimization Toolbox is required to solve the inverse
problem. It provides quadratic programming solvers, such as
quadprog, for problems with equality constraints and nonnegative
weights. Make sure the toolbox is installed before running the
code.
========================================================================
MAIN IDEA
========================================================================
Different weight distributions can define different discrete elastic
models on the same cell complex. The inverse problem provides a way
to identify these weights from observed displacement data.
========================================================================