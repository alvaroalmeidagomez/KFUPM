CORNER-CONCENTRATED WEIGHT RECOVERY - MATLAB R2017b

Run run_elasticity_unit_cube.m. Optimization Toolbox is required.
Enter the total mesh vertex count (default 343, minimum 40).
The experiment counts are 1, 10, 20, 30, 40 and 50 displacement fields.
Only one model is studied: both volume and surface area weights are
concentrated near (0,0,0). The opposite face x=1 is fixed.
The geometric measures are used internally only to normalize the
concentrated weights; no geometric model is solved or plotted.
Total volume = 1; total Neumann surface area = 5.

Three figures are produced on successful recovery:
1. mesh_weights.png: mesh, true volume and surface area weights.
2. recovery_noise_free.png: true, recovered and pointwise absolute
   errors for both weight types, only at zero noise and 50 experiments.
3. noise_CornerBoth.png: both mean absolute error (MAE) maps together.

CSV tables and a MAT file are saved in cube_corner_boundary20_results.
The default is five noise replicates; increase to 30 for publication.
The 50 load cases include smooth spatially varying random fields,
with a fixed RNG seed. Distinct loads need not imply independent data.
Check nullity and singular values, solver flags and strain warnings.
If the noise-free recovery fails, no recovery figure is produced.
This revision has not been executed in MATLAB R2017b.

DISPLAY UPDATE
All three figures open at full screen size with larger fonts and markers.
PNG exports are 5400 pixels wide at 300 dpi (heights 2100, 3600, 2400).
Editable FIG files are also saved. The inverse objective is unchanged.

ERROR METRICS
MAEVolume = mean(abs(Vhat-V)) over all vertices.
MAESurface = mean(abs(Ahat-A)) over Neumann vertices only.
Heatmaps and summary report arithmetic means of per-replicate MAE
for successful feasible solves; counts and standard deviations are saved.
Euclidean errors and relative Euclidean errors remain separate diagnostics
for comparison with the stability theorem. No median aggregation is used.

MESH SAMPLING
Boundary vertices = round(0.20*N), including all eight corners.
Interior vertices = N - round(0.20*N). Additional boundary points
are allocated across six faces with counts differing by at most one.
Seeded maximin sampling spreads points on faces and inside the cube.
The code checks that every vertex is used and that the actual mesh
boundary matches the requested count. mesh_statistics.csv records
counts, actual boundary percentage, and mesh connectivity statistics.
The minimum N is 40 so the eight corners fit the boundary budget.
