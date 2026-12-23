Elasticity on the unit square
=============================

How to run the experiment
-------------------------

1. Extract the ZIP file. Keep the two MATLAB files together.
2. Open the folder in MATLAB and run

       run_elasticity_square_validation

3. Enter a whole number greater than 100. It is a target vertex count.
   Complete uniform grids are used instead of local refinements.
   Base counts: hexagonal 115, quadrilateral 100.
   The larger grid is always strictly finer than its base grid.
   Actual counts are printed and recorded in the tables and figures.

The code targets MATLAB R2017b and uses quadprog from Optimization Toolbox.
Large meshes need more memory and time because the solver uses dense
matrices for the eigenvalue calculations.

Where to find the results
-------------------------

The program creates two folders in the current working folder.

    square_validation_results_uniform_bravais_m30_m50/hexagonal/
    square_validation_results_uniform_bravais_m30_m50/quadrilateral/

Each folder contains 43 CSV tables, one results.mat file and five figures.
Each figure has an editable FIG file and a PNG file at 300 dpi. A new run
updates the files in these folders.

Start with scientific_summary.csv for the main results. Each CSV has an
N column. Rows for the base mesh come first, followed by the requested mesh.
Vertex numbers are local to each mesh. The same vertex number can refer to
different points in the two meshes.

Figures
-------

Figures 1 and 5 show the base mesh at the top and the larger mesh below.
Figures 2, 3 and 4 show the base mesh on the left and the larger mesh on
the right. Each pair of panels shares a color scale on the right.
Darker cells show larger values.

Each panel has two rows for 30 and 50 training fields. The columns show
0%, 5% and 10% noise in the training displacements. The number in each
cell is the mean over the runs for that setting.

1. figure1_weights
   Mesh and recovered weights for 30 and 50 training fields with no
   displacement noise. Red points mark the fixed bottom side.

2. figure2_test_error
   Mean absolute error (MAE) and mean relative L2 error for 20 tests.

3. figure3_uniform_weight_mse
   Mean squared error (MSE) between recovered and uniform weights.
   When the smallest MSE is positive and the largest is at least 20 times
   as large, the color key says "MSE (log scale)". The numbers in the
   cells always show the original MSE values.

4. figure4_uniform_weight_mean_relative
   Mean absolute relative difference from uniform weights, in percent.

5. figure5_combined_statistics
   Mean and population variance of the two sets of weights at each vertex.
   Both sets use data without displacement noise.

To draw all figures again without running the solver, go to the same
working folder and run

    elasticity_square_validation('replot')

This command uses the saved vertex positions and edges. Run the full
experiment once to replace meshes made with an earlier version.

The program checks both saved files before it draws the figures. If an
export fails, it gives a warning and writes details to graphics_errors.txt
in the affected folder. An earlier figure may remain there.

How the meshes are built
------------------------

The staggered lattice uses generators (1/q,0) and (1/(2*q),1/m),
where m is the nearest even integer to 2*q/sqrt(3). The angle approaches
60 degrees under refinement. Full triangles are congruent and nearly
 equilateral; vertical boundary triangles are congruent right triangles.
No random perturbation or clipped horizontal rows are used.
The Cartesian mesh consists exclusively of identical squares.
Both meshes have zero perturbation, zero curvature and no oscillations.

The code uses only polygon edges to find the neighbors of each vertex.
It checks the vertex count, cell orientation, convexity and shared edges.
The area must be 1, the perimeter 4 and the Neumann boundary length 3.

How to check mesh refinement
----------------------------

The maximum edge length and cell diameter are O(1/sqrt(N)).
For triangles the diameter equals the longest edge; for squares it is
sqrt(2) times the side length.
They can increase between two nearby values of N when the layout changes.
The distance between opposite corners of the whole square stays sqrt(2).

Open cell_complex_information.csv to compare the two mesh sizes. It lists
the median and maximum edge lengths, the longest edge of each type and h.
The last two size measures multiply L and h by sqrt(N) to check the rate.

How the experiment works
------------------------

The bottom side has zero displacement. The other three sides have
prescribed traction. Both Lame parameters are 1.

All four meshes use the same 120 polynomial fields. The program selects
50 fields for training and 20 separate fields for testing. The other 50
fields are unused. It first fits the weights with 30 training fields, then
with all 50. The random seed for these fields is 42.

Only the training displacements receive measurement noise. Each training
size uses one fit at 0% noise and three repeats at each of 5% and 10%.
This gives 14 fits per mesh and 56 in total. The code reuses the same noise
directions for the two training sizes and the two positive noise levels.

The inverse problem fits nonnegative weights to the equilibrium equations.
The domain weights sum to 1. The Neumann weights sum to 3. The forward
problem uses these weights to predict displacements for the 20 test loads.
If the system has more than one solution, the solver uses the one with
the smallest Euclidean norm.

All displacement prediction errors use strictly interior vertices only,
including both reference models. Boundary conditions and training remain
unchanged. MAE is the average length of the error vector at an interior vertex. RMSE is the
square root of the mean squared length. The relative L2 error divides the
error norm by the exact displacement norm for each test.

The code also tests two reference models. ReferenceID 1 uses uniform
weights. ReferenceID 2 shares each cell area equally among its vertices
and each Neumann edge length among its free endpoints. The reference
weights are comparison values. The exact inverse weights are unknown.

How to read the saved data
--------------------------

Each results.mat file contains two structures. Base holds the base-grid
results. Requested holds the larger mesh. For example, Base.P contains
the coordinates of the first mesh and Requested.P those of the second.

    P0       Original unperturbed coordinates
    P        Coordinates used for all calculations
    T        Vertex numbers of each cell, in counterclockwise order
    E        Polygon edges
    B        Boundary edges
    D        Vertices on the fixed side
    J        Free vertices on the Neumann boundary
    interior Interior vertex IDs used for all prediction errors
    n        Uniform grid dimensions
    h        Largest cell diameter
    weights  Fitted weights by training size, noise level and repeat

Some original column names use Volume for domain area and Area for
Neumann length. The first N entries in each weight vector belong to the
domain. The remaining entries follow the vertex order in J.

The arrays repeat the zero-noise fit to keep the same dimensions at every
noise level. The tables count this fit once. In the table of consecutive
changes, the current fit uses 50 fields, so its distance to the final
50-field fit is zero by definition.

Straight edge visualization
---------------------------
All plotted edges are the actual straight numerical edges.
