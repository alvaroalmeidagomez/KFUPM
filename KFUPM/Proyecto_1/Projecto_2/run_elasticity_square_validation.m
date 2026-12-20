% =========================================================================
% Numerical experiments for vertex-based discrete elasticity
%
% Developed at King Fahd University of Petroleum and Minerals (KFUPM)
% Interdisciplinary Research Center for Industrial Nuclear Energy
% Dhahran, Saudi Arabia
%
% Compatible with MATLAB R2017b
% Requires Optimization Toolbox
% =========================================================================

clear;
clc;
close all;

%% Numerical experiments
%
% Experiment 1: Cell complex and manufactured solutions
%
% Generate a two-dimensional triangular cell complex
% on the unit square [0,1]^2.
%
% Regular Cartesian grid with n vertices per side and N=n^2.
% The Dirichlet boundary is the bottom edge (y = 0), while
% the remaining three sides define the Neumann boundary.
%
% Generate 120 analytical manufactured solutions of the
% continuous linear elasticity problem:
%
%       50 solutions for training; 50 unused.
%       20 independent solutions for testing.
%
% Experiment 2: Joint inverse problem
%
% Recover common area and boundary weights using different
% numbers of training displacement fields:
%
%       m = 30, 50.
%
% The objective function is the mean squared equilibrium
% residual across the selected training experiments.
%
% Consider displacement noise levels of 0, 5, and 10 percent,
% with three independent realizations for each positive
% noise level.
%
% Experiment 3: Forward problem and validation
%
% Use the recovered area and boundary weights to solve
% the forward problem for the 20 independent testing loads.
%
% Compare the numerical displacement fields obtained using
% the vertex-based methodology with the corresponding
% analytical solutions of continuous linear elasticity.
%
% The prediction error is measured using the mean absolute
% error (MAE) and the root mean squared error (RMSE).
%
% Experiment 4: Comparison with uniformly distributed weights
%
% Compare the recovered area and boundary weights with
% uniformly distributed reference weights:
%
%       V_i = 1/N,
%       A_i = 3/N_N,
%
% where N is the total number of vertices and N_N is the
% number of Neumann vertices.
%
% The differences are measured using the mean squared
% error (MSE) for area and boundary weights separately.

%% Display general information

disp('============================================================');
disp('NUMERICAL EXPERIMENTS FOR DISCRETE ELASTICITY');
disp('============================================================');
disp('King Fahd University of Petroleum and Minerals (KFUPM)');
disp('IRC for Industrial Nuclear Energy');
disp('Dhahran, Saudi Arabia');
disp('============================================================');
disp(' ');
disp('Experiment 1: Cell complex and manufactured solutions');
disp('Experiment 2: Joint recovery of area and boundary weights');
disp('Experiment 3: Forward problems and analytical validation');
disp('Experiment 4: Comparison with uniformly distributed weights');
disp(' ');

%% Display experimental configuration

disp('============================================================');
disp('EXPERIMENTAL CONFIGURATION');
disp('============================================================');
disp('Domain: Two-dimensional unit square');
disp('Dirichlet boundary: y = 0');
disp('Neumann boundary: Remaining three sides');
disp('Boundary vertices: n^2-(n-2)^2');
disp('Total domain area: 1');
disp('Neumann boundary length: 3');
disp('Lame parameters: lambda = 1, mu = 1');
disp('Manufactured solutions: 120 (unnormalized)');
disp('Random amplitude factors: 1e-3 to 1e3 (log-uniform)');
disp('Training solutions: 50');
disp('Testing solutions: 20');
disp('Training sample sizes: 30, 50');
disp('Displacement noise levels: 0, 5, 10 percent');
disp('Independent noise realizations: 3');
disp('============================================================');
disp(' ');

%% Set the working path

addpath(fileparts(mfilename('fullpath')));

%% Run the numerical experiments

% The program asks for the total number of vertices (default: 343).
% Non-square counts are adjusted by rounding the square root.
%
% The inverse problem is solved using the training solutions.
% The testing solutions are not used to recover the weights.
%
% The program generates the following figures:
%
% Figure 1: Cell complex and recovered weights without noise.
% Figure 2: Absolute MAE and mean relative displacement error over 20 tests.
% Figure 3: Mean squared deviations from uniform weights.
% Tables: recovered versus uniform spatial statistics by weight type.
% Figure 4: Mean relative errors (%) against uniform weights.
% CSV diagnostics include spatial relative statistics and paired changes.
% Figure 5: Noise-free cumulative statistics: domain area (top)
% and Neumann boundary length (bottom), with means and variances.
% A single shared cell complex is centered on the left.
% Additional tables: consecutive changes, peak vertex variance,
% geometric quadrature deviations and forward constraint audit.
% Additional CSV: reference forward predictions, paired comparisons and KKT audit.
% Groups: [30 50].
% RMSE and all-noise variance remain in numerical tables.
%
% Numerical tables and figures are automatically saved in
% the square_validation_results_statistics_grid_m30_m50 directory.

tic;

elasticity_square_validation;

elapsedTime = toc;

%% End of the numerical experiments

disp(' ');
disp('============================================================');
disp('Numerical experiments completed.');
disp('============================================================');
fprintf('Total computational time: %.2f seconds\n', elapsedTime);
fprintf('Total computational time: %.2f minutes\n', elapsedTime/60);
disp('Results directory: square_validation_results_statistics_grid_m30_m50');
disp('============================================================');