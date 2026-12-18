% =========================================================================
% Numerical experiments for vertex-based discrete elasticity
%
% Developed at King Fahd University of Petroleum and Minerals (KFUPM)
% Interdisciplinary Research Center for Industrial Nuclear Energy
% Dhahran, Saudi Arabia
%
% Compatible with MATLAB R2017b
% =========================================================================

clear;
clc;
close all;

%% Numerical experiments
%
% Experiment 1: Forward problems
% For each of the geometric and radial weight distributions,
% solve two separate loading experiments on the same cell complex:
%
%       f^(1)(x,y) = [0; -0.05],
%       f^(2)(x,y) = [0.05; 0].
%
% Both use traction [0; -0.10] on the Neumann boundary and
% zero displacement on the Dirichlet boundary.
%
% Experiment 2: Joint inverse problem
% For each weight distribution, recover one common set of volume
% and boundary weights from both displacement fields. The objective
% is the mean squared equilibrium residual across the two loads,
% and displacement noise is measured in the root-mean-square sense.
% The geometric and radial models are reconstructed separately.
%
% Experiment 3: Response to an additional body force
% Use the weights recovered jointly from the two noise-free fields
% to solve the forward problem under the additional body force:
%
%       f_new(x,y) = [-0.01; -0.01].
%
% Keep the same boundary conditions and elastic parameters.
% This additional load is not used to recover the weights.

%% Display general information

disp('============================================================');
disp('NUMERICAL EXPERIMENTS FOR DISCRETE ELASTICITY');
disp('============================================================');
disp('King Fahd University of Petroleum and Minerals (KFUPM)');
disp('IRC for Industrial Nuclear Energy');
disp('Dhahran, Saudi Arabia');
disp('============================================================');
disp(' ');
disp('Experiment 1: Two forward loads per weight distribution');
disp('Experiment 2: Joint recovery from two displacement fields');
disp('Experiment 3: Response to an additional body force');
disp(' ');

%% Numerical options

opts = struct();

% Show the actual deformation without artificial scaling.
opts.deformationScale = 1;

% Display numerical results; both forward loads share Figure 2.
% Figure 3 shows recovered V and absolute and relative errors (percent).
% All relative errors in exported tables are expressed in percent.
opts.plot = true;

% The two recovery loads are fixed in elasticity_unit_disk.m.
% The tested noise levels are 0, 0.1, 1, 5, and 10 percent.

%% Run the numerical experiments

% The program asks for the total number of vertices (default: 160).
% Use 500 vertices to reproduce the mesh size described in the paper.
results = elasticity_unit_disk([], opts);

% Access the two displacement fields, for example:
% results.geometric(1).U(:,:,1)  % first force, geometric model, no noise
% results.geometric(1).U(:,:,2)  % second force, same weights
% results.geometric(1).eta      % RMS displacement noise over both loads
% results.response.forceComparison compares the extra load with each force.

%% Export numerical tables
writetable(results.report,'absolute_weight_errors.csv');
writetable(results.relativeReport,'relative_weight_errors.csv');
writetable(results.experimentTable,'errors_per_load.csv');
writetable(results.displacementReport,'mean_relative_displacement.csv');
writetable(results.recoveryTable,'inverse_recovery.csv');
writetable(results.response.summary,'new_force_summary.csv');
writetable(results.response.forceComparison,'new_force_comparison.csv');
save('results.mat','results');

%% End of the numerical experiments

disp(' ');
disp('============================================================');
disp('Numerical experiments completed.');
disp('============================================================');
