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
% Experiment 1: Forward problem
% Compare the displacement fields obtained using geometric
% and radial volume weights on the same cell complex.
%
% Experiment 2: Inverse problem
% Recover the volume and boundary weights from displacement
% data with different noise levels.
%
% Experiment 3: Response to a new body force
% Use the weights recovered from noise-free data to solve
% the forward problem under a new body force:
%
%       f_new(x,y) = [-0.01; -0.01].
%
% Keep the original boundary conditions and elastic parameters.
% Compare the mechanical response of the recovered models.

%% Display general information

disp('============================================================');
disp('NUMERICAL EXPERIMENTS FOR DISCRETE ELASTICITY');
disp('============================================================');
disp('King Fahd University of Petroleum and Minerals (KFUPM)');
disp('IRC for Industrial Nuclear Energy');
disp('Dhahran, Saudi Arabia');
disp('============================================================');
disp(' ');
disp('Experiment 1: Forward problem');
disp('Experiment 2: Inverse problem');
disp('Experiment 3: Response to a new body force');
disp(' ');

%% Numerical options

opts = struct();

% Show the actual deformation without artificial scaling.
opts.deformationScale = 1;

% Display the numerical results and figures.
opts.plot = true;

%% Run the numerical experiments

% The program asks for the total number of vertices.
results = elasticity_unit_disk([], opts);

%% End of the numerical experiments

disp(' ');
disp('============================================================');
disp('Numerical experiments completed.');
disp('============================================================');
