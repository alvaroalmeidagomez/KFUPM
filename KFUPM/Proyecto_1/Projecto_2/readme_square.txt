Elasticity on the unit square
=============================

How to run the experiment
-------------------------

1. Extract the ZIP file. Keep the two MATLAB files together.
2. Open the folder in MATLAB and run

       run_elasticity_square_validation

3. Enter a whole number greater than 100. The program uses that exact
   number of vertices. For example, if you enter 343, it runs these cases.

       Mesh type          First mesh       Second mesh
       Hexagonal              100              343
       Quadrilateral          100              343

The code targets MATLAB R2017b and uses quadprog from Optimization Toolbox.
Large meshes need more memory and time because the solver uses dense
matrices for the eigenvalue calculations.

Where to find the results
-------------------------

The program creates two folders in the current working folder.

    square_validation_results_local_mesh_m30_m50/hexagonal/
    square_validation_results_local_mesh_m30_m50/quadrilateral/

Each folder contains 43 CSV tables, one results.mat file and five figures.
Each figure has an editable FIG file and a PNG file at 300 dpi. A new run
updates the files in these folders.

Start with scientific_summary.csv for the main results. Each CSV has an
N column. Rows for 100 vertices come first, followed by the requested mesh.
Vertex numbers are local to each mesh. The same vertex number can refer to
different points in the two meshes.

Figures
-------

Figures 1 and 5 show 100 vertices at the top and the larger mesh below.
Figures 2, 3 and 4 show 100 vertices on the left and the larger mesh on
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

This command uses the saved vertex positions. Run the full experiment
to generate the corrected meshes. Older results use a different folder.

The program checks both saved files before it draws the figures. If an
export fails, it gives a warning and writes details to graphics_errors.txt
in the affected folder. An earlier figure may remain there.

How the meshes are built
------------------------

The hexagonal mesh has six-sided cells in the interior. Quadrilaterals
and pentagons close the honeycomb at the sides of the square.

The quadrilateral mesh starts with a rectangular grid. To add one vertex,
the code replaces two adjacent cells with three quadrilaterals.

Each vertex moves by at most 10% of the shortest edge that touches it.
Boundary vertices slide along their side. The four corners stay fixed.
The same input gives the same mesh. The mesh stays fixed when the level
of measurement noise changes.

The code uses only polygon edges to find the neighbors of each vertex.
It checks the vertex count, cell orientation, convexity and shared edges.
The area must be 1, the perimeter 4 and the Neumann boundary length 3.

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

MAE is the average length of the error vector at a vertex. RMSE is the
square root of the mean squared length. The relative L2 error divides the
error norm by the exact displacement norm for each test.

The code also tests two reference models. ReferenceID 1 uses uniform
weights. ReferenceID 2 shares each cell area equally among its vertices
and each Neumann edge length among its free endpoints. The reference
weights are comparison values. The exact inverse weights are unknown.

How to read the saved data
--------------------------

Each results.mat file contains two structures. Base holds the 100-vertex
results. Requested holds the larger mesh. For example, Base.P contains
the coordinates of the first mesh and Requested.P those of the second.

    P0       Coordinates before the small random moves
    P        Coordinates used for all calculations
    T        Vertex numbers of each cell, in counterclockwise order
    E        Polygon edges
    B        Boundary edges
    D        Vertices on the fixed side
    J        Free vertices on the Neumann boundary
    n        Grid dimensions before adding extra vertices
    h        Largest cell diameter
    weights  Fitted weights by training size, noise level and repeat

Some original column names use Volume for domain area and Area for
Neumann length. The first N entries in each weight vector belong to the
domain. The remaining entries follow the vertex order in J.

The arrays repeat the zero-noise fit to keep the same dimensions at every
noise level. The tables count this fit once. In the table of consecutive
changes, the current fit uses 50 fields, so its distance to the final
50-field fit is zero by definition.

Mesh refinement checks
----------------------
The honeycomb uses shorter boundary strips. The quadrilateral layout
uses only local cell replacements and checks their available capacity.
Random moves are reduced if needed to preserve convexity.
Every mesh must satisfy max edge <= 5/sqrt(N) and h <= 8/sqrt(N).
The cell_complex_information.csv table reports maximum and minimum edge
lengths, boundary-to-interior links, interior edges, boundary edges,
and the scaled quantities sqrt(N)*max edge and sqrt(N)*h.
These bounds concern vertices in the same cell or joined by an edge,
not arbitrary pairs of vertices in the unit square.
