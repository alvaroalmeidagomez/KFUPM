========================================================================
VERTEX-BASED STATIONARY LINEAR ELASTICITY
========================================================================

Developed at King Fahd University of Petroleum and Minerals (KFUPM)
Dhahran, Saudi Arabia
IRC for Industrial Nuclear Energy

------------------------------------------------------------------------
DESCRIPTION
------------------------------------------------------------------------

This MATLAB project investigates a vertex-based discretization of the
stationary linear elasticity problem in two-dimensional domains: the unit
square and the unit disk. The associated cell complexes are constructed
using Delaunay triangulations of regular and randomly distributed vertices.

The numerical experiments compare the behavior of the proposed method
under different boundary conditions, mesh configurations, degrees of mesh
randomness, and numbers of vertices.

------------------------------------------------------------------------
PROJECT STRUCTURE
------------------------------------------------------------------------

The project contains four main folders:

Experiment_1/
    Stationary linear elasticity on the unit square with mixed
    Dirichlet-Neumann boundary conditions.

Experiment_2/
    Stationary linear elasticity on the unit square with Dirichlet
    conditions imposed on the entire boundary.

Experiment_3/
    Stationary linear elasticity on the unit disk with mixed
    Dirichlet-Neumann boundary conditions.

Experiment_4/
    Stationary linear elasticity on the unit disk with Dirichlet
    conditions imposed on the entire boundary.

Each experiment contains two subfolders:

    Part_1/
        Generates numerical results comparing regular and fully random
        mesh configurations for the corresponding elasticity problem.

    Part_2/
        Investigates the numerical behavior as the mesh configuration
        varies from fully regular to fully random, considering different
        numbers of vertices and degrees of mesh randomness.

Directory overview:

    Project/
    |-- Experiment_1/
    |   |-- Part_1/
    |   `-- Part_2/
    |-- Experiment_2/
    |   |-- Part_1/
    |   `-- Part_2/
    |-- Experiment_3/
    |   |-- Part_1/
    |   `-- Part_2/
    `-- Experiment_4/
        |-- Part_1/
        `-- Part_2/

------------------------------------------------------------------------
REQUIREMENTS
------------------------------------------------------------------------

MATLAB R2017b.

------------------------------------------------------------------------
EXECUTION
------------------------------------------------------------------------

1. Open MATLAB R2017b.
2. Navigate to the project directory.
3. Open the desired Experiment_1, Experiment_2, Experiment_3, or
   Experiment_4 folder and select Part_1 or Part_2.
4. Set the selected subfolder as the MATLAB Current Folder.
5. Open the main MATLAB .m file in that folder and check its function
   name and input arguments.
Alternatively, open the .m file in the MATLAB Editor and run it using
an appropriate function call.

------------------------------------------------------------------------
NOTES
------------------------------------------------------------------------

- Part_1 is intended for direct comparisons between regular and fully
  random meshes.
- Part_2 is intended for parameter studies involving mesh randomness
  and the number of vertices.
- Consult the header comments of each MATLAB file for the exact entry
  point, supported arguments, and numerical outputs.
- Computational time and memory requirements may increase substantially
  as the number of vertices grows.

========================================================================