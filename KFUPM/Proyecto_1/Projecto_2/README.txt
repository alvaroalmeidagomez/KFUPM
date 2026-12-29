TWO-DIMENSIONAL LINEAR ELASTICITY
MATLAB R2017b with Optimization Toolbox

Run the experiment
1. Extract this folder to a new location. Keep both M files together.
2. Run run_elasticity_square_validation.m in MATLAB.
3. Enter 50000 to use the target sizes in the paper. Enter 144 for a
   small numerical check. Complete patterns can exceed the target.
4. Test 1 is selected by default. Set opts.testIndex to any integer
   from 1 to 20 to select another test.

The driver clears the workspace and closes open figures, as in the
original script. Files are written to Folder_2 next to the driver.
A new run in the same directory replaces the previous numerical outputs.
Use separate directories to keep different runs.

What appears in MATLAB
The command window gives one summary for each of the eight meshes.
The proposed model uses 50 training fields and zero training noise.
FEM uses no training. The table gives the mean absolute error, mean
relative field error in percent, mean and sample SD of the correlation,
the number of valid tests and the correlation for the selected test.
The five visible windows show the four coarse meshes together and
one Figure 5 displacement comparison for each family. The original
appendix plots are exported in the background.

What to send for the next revision
Folder_2/paper_update.zip is a compact archive of the numerical results.
It contains the main table, the full statistical summaries, all individual
test and fit scores, the profile data, the mesh and weight properties,
and the test indices. It excludes large vertex files, images and MAT data.
If compression is unavailable, send main_results.csv and the CSV and TXT
files from appendix, excluding the two large pointwise CSV files.
If the test, resolution or random fields change, also send the new plots.

How to read the results
For each load, PearsonX and PearsonY compare matching numerical and
analytical values of each signed component over strictly interior
vertices. MeanXY is (PearsonX + PearsonY)/2 for that load. MeanRho is
the arithmetic mean of MeanXY over valid test loads. A constant or
numerically constant component gives NaN and no MeanXY for that load.
PearsonMagnitude compares the two displacement magnitudes separately.
No Statistics and Machine Learning Toolbox is needed.
Correlations describe linear association. An amplitude error or a
constant offset can leave a component correlation unchanged.
MAE is the mean Euclidean nodal error. RelativeL2Pct is 100 times
the ratio of two discrete field norms over all interior vertices.
MRE is the mean of the per-load RelativeL2Pct values.
For positive noise levels, first average the three fits of each load.
Only loads complete for that measure enter the statistics. Sample
variance and standard deviation divide by the valid count minus one.
These are descriptive summaries of the 20 loads. Noise fits of one load
are repeated measurements. The first-test tables use the first fit.

Files in Folder_2
  main_results.csv       Main comparison including the selected test
  results.mat            Saved solutions, weights, settings and correlations
  coarse_meshes.png      Mesh geometry for the paper
  comparison_all_meshes.png   Complete comparison of displacement errors
  diagonal, cartesian, hexagonal and circular    Six plots per family
  appendix               Detailed tables below


Files in Folder_2/appendix
  statistics.csv       Six metrics for every mesh and setting. Includes
                       count, mean, SD, median, min, max and variance.
  test_metrics.csv     All 2400 test and fit rows, including FEM.
  test_means.csv       1120 rows after averaging noise repeats per load.
  selected_test.csv    56 selected-load rows using the first fit.
  selected_profile.csv The component and magnitude correlations along
                       y=0.5 for the selected load with zero noise.
  profile_samples.csv  The 121 points from x=0 to x=1, the exact solution
                       and the interpolated values for both models and FEM.
  weight_deviations.csv  MSE and MRD of the area and boundary weights.
  mesh_properties.csv    Counts, cell diameters and areas.
  run_info.txt           Runtime, test order and training order.
  The original four error tables and two pointwise error files are retained.

The profile uses the same P1/Q1 interpolation as Figure 5, including
the two endpoints. Profile measurements never enter the field summaries.
TrainingSize and NoisePct are set to zero for FEM as labels only.
The five-dimensional array Results.mesh{k,j}.testCorrelation uses the
indices load, metric, training size, noise level and repeat. Its columns
are given by Results.correlationColumns. FEM.testCorrelation is 20 by 4.
Use the Method, Family, N and PolynomialID columns to match records.

Verification and reuse
To check the code before a large run, enter
  elasticity_square_validation('selftest')
To reuse a saved solution and choose another test, run the following
commands in the folder that contains the M files.
  o = struct('outputDir',fullfile(pwd,'Folder_2'),'testIndex',7);
  R = elasticity_square_validation('replot',o);
Replot reads results.mat without modifying it. It refreshes all tables,
the compact archive and the plots. Compatible older MAT files without
correlations are upgraded in memory using their saved weights. This may
require new forward solves for noisy fields. Replot does not refit weights.
