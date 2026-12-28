Linear elasticity on the unit square
====================================

King Fahd University of Petroleum and Minerals (KFUPM)
Interdisciplinary Research Center for Industrial Nuclear Energy
Dhahran, Saudi Arabia

Getting started
---------------

Place elasticity_square_validation.m and run_elasticity_square_validation.m
in the same folder and open that folder in MATLAB R2017b. The inverse
problem requires quadprog from Optimization Toolbox. The finite element
implementation is included and does not require PDE Toolbox.

Run the following command and enter an integer greater than 100:

    run_elasticity_square_validation

To specify the second requested vertex count directly, use, for example:

    Results = elasticity_square_validation(400);

The program compares diagonal, Cartesian, hexagonal and circular cell
complexes at two resolutions. Results are written to square_fem_results
in the current folder. A new run updates files with the same names.
Change opts.outputDir to preserve separate runs.

Mesh options
------------

The default opts.meshMode = 'uniform' preserves complete repeating mesh
patterns. The actual vertex count can exceed 100 or the requested N.
The base mesh counts are 113, 100, 115 and 121 vertices for the diagonal,
Cartesian, hexagonal and circular families, respectively.

The diagonal family uses repeated diamond cells with triangular boundary
half-cells. The Cartesian family uses a regular grid of quadrilaterals,
without extra diagonals. The hexagonal family uses a staggered triangular
lattice with a six-neighbor interior pattern. The circular family uses a
transformed quadrilateral grid centered in the square. Its connectivity
repeats, but its cells are not all geometrically congruent.

Other supported modes are opts.meshMode = 'exact' and 'original'. The exact
mode attempts the requested vertex counts and may introduce local cell
subdivisions. The original mode reproduces earlier complete patterns, and
its actual counts may differ from the requested values.

The code checks vertex uniqueness, orientation, convexity, edge sharing,
cell areas and the square boundary. Vertices are not randomly perturbed.
Consult the actual N and hMax in the mesh-properties table when comparing
refinement levels. Uniformity of connectivity does not by itself imply
identical cell shapes or guaranteed convergence.

Experiment
----------

Both methods use the same vertices, cells, material parameters and 20
noise-free test loads on each mesh. Both Lame parameters are one.
Displacement vanishes on the bottom side, and analytical tractions are
applied on the other three sides. Seed 42 generates 120 polynomial fields.
The training sets have 30 and 50 fields, with the first 30 contained in
the second set. The 20 test fields are distinct from the training fields.

The proposed method estimates a local least-squares gradient using edge
neighbors. The inverse problem recovers nonnegative domain and Neumann
boundary weights whose sums are 1 and 3, respectively. For each training
size, there is one fit at 0% noise and three independent fits at each
positive training noise level (5% and 10%). Only training displacements
receive noise.

FEM uses conforming P1 triangles and isoparametric Q1 quadrilaterals.
Quadrilaterals are not split for the FEM calculation. Body forces use a
3 by 3 Gauss rule, with a triangle mapping for P1 elements. Boundary
tractions use three-point Gauss quadrature on each Neumann edge. FEM is
independent of training size, noise and recovered weights.

Error definitions
-----------------

All errors compare numerical displacements with the analytical solution
at ORIGINAL INTERIOR VERTICES. No interpolated values enter the errors.
For a test s and an interior vertex v_i, define

    e_i = sqrt((ux_num(i)-ux_exact(i))^2 +
               (uy_num(i)-uy_exact(i))^2).

The pointwise absolute error is e_i. The pointwise relative error (%) is

    100 * e_i / sqrt(ux_exact(i)^2 + uy_exact(i)^2).

A pointwise relative error is undefined where the analytical displacement
has zero or numerically negligible magnitude. Such entries are written
as NaN and displayed as gray crosses in Figure 6.

For one test, the mean absolute error (MAE) is the arithmetic mean of e_i
over all interior vertices. The relative L2 error (%) is 100 times the
Euclidean norm of the full interior error vector divided by the Euclidean
norm of the analytical interior displacement vector. This is NOT the
arithmetic mean of the pointwise relative percentages.

For the ensemble summaries, the program averages each test's MAE or
relative L2 error over the 20 tests. At positive training noise levels,
results are also averaged over the independent fits.

Tables
------

The program writes seven CSV files in square_fem_results:

1. mesh_properties.csv
   Mesh family, requested and actual vertex counts, interior and boundary
   counts, edge and cell counts, maximum cell diameter (hMax), and minimum
   and maximum cell areas.

2. mean_absolute_error.csv
   MAE averaged over the 20 test experiments, with separate columns for
   the proposed model's training sizes and noise levels and one FEM column.

3. mean_relative_error_percent.csv
   Relative L2 error (%) averaged over the 20 test experiments, with the
   same method columns as the preceding table.

4. selected_test_mean_absolute_error.csv
   Interior-vertex MAE for the single test selected by opts.testIndex.

5. selected_test_relative_error_percent.csv
   Relative L2 error (%) for the selected test, not a mean of pointwise
   relative percentages.

6. selected_test_pointwise_absolute_error.csv
   One row per original interior vertex and mesh resolution. Contains
   coordinates and separate FEM, Proposed m=30 and Proposed m=50 errors.

7. selected_test_pointwise_relative_error_percent.csv
   The corresponding pointwise relative percentages. Undefined ratios
   appear as NaN.

The selected-test aggregate tables use the 0% training-noise fit.
The pointwise files also use the 0% training-noise fit. CSV values
retain more precision than the displayed figure labels.

Figures
-------

comparison_all_meshes summarizes the two ensemble errors for the eight
meshes. Each mesh-family folder contains six figures:

1. figure1_weights: mesh geometry and weights recovered at 0% noise.
2. figure2_test_error: mean displacement errors for the proposed method
   and FEM at the two resolutions.
3. figure3_uniform_weight_mse: mean squared deviations from uniform
   domain and boundary weights.
4. figure4_uniform_weight_mean_relative: mean absolute relative
   deviations from uniform weights.
5. figure5_displacements: analytical field, FEM and proposed solutions
   with m=30 and m=50 for the selected test at both resolutions.
6. figure6_selected_test_errors: pointwise absolute and relative errors
   for the SAME test as Figure 5, at original interior vertices.

Figure 5 uses test 1 by default. Color represents displacement magnitude;
arrows represent direction. Its lower panels show signed displacement
profiles along y = 0.5. The analytical field is evaluated directly from
the polynomial. Numerical profiles use P1 or Q1 interpolation solely for
display. No profile interpolation is used in the error calculations.
Both resolutions share the displacement color scale. When needed, the
magnitude display uses a shifted logarithmic scale, with the color key
labeled in physical displacement units.

Figure 6 has three method columns: FEM, Proposed m=30 and Proposed m=50.
Its four rows show absolute and relative errors for the two resolutions.
To avoid a repeated FEM display, the FEM maps are shown ONLY for the
finer resolution; the proposed method is shown at both resolutions.
This is a display choice: FEM is still calculated for both meshes and
reported in the CSV files. Figure 6 has two independent colorbars, one
for absolute errors and one for relative errors (%). Each scale is shared
by the displayed methods and resolutions. Gray crosses indicate points
where the pointwise relative error is undefined. These maps contain
pointwise values, not averages.

The script saves 300 dpi PNG images and editable MATLAB FIG files.
Set opts.showFigures = false to export without keeping windows open.
Set opts.makeFigures = false to skip plotting during calculation.

Changing the test and inspecting saved data
------------------------------------------

Keep results.mat in the output folder. To redraw the figures and rewrite
the selected-test CSV files for test 7 without resolving the models, run:

    elasticity_square_validation('replot',struct('testIndex',7));

Choose a test index from 1 to 20. If using a custom output folder, pass
outputDir in the options. Set opts.testIndex in the run script to choose
the test for the initial run.

In Results.mesh{k,j}, k=1,2,3,4 selects diagonal, Cartesian, hexagonal or
circular; j=1,2 selects the base or refined mesh. For example:

    G = Results.mesh{1,2};
    s = Results.testIndex;
    Uexact = reshape(G.exact(:,s),2,[])';
    Ufem   = reshape(G.FEM.U(:,s),2,[])';
    U30    = reshape(G.proposedU(:,s,1),2,[])';
    U50    = reshape(G.proposedU(:,s,2),2,[])';

Each row contains [u_x,u_y] at a vertex in G.P. G.test(s) identifies the
polynomial. G.MAE and G.MREpercent have two training-size rows and three
noise-level columns. G.testMAE and G.testRelativePercent are indexed by
test, training size, noise level and repeat. Unused repeats are NaN.

Verification
------------

    ok = elasticity_square_validation('selftest');

The self-test checks mesh construction, finite element assembly, affine
patch fields, a polynomial virtual-work identity and the error routine.
It includes uniform-mode mesh cases and returns true on success without
running weight recovery or writing experiment results.

The source is intended for MATLAB R2017b. Numerical and graphical
execution should be verified on the target MATLAB installation; a
successful static inspection alone does not establish full validation.
