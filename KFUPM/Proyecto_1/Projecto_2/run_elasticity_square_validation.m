% Compare the proposed vertex model, FEM and the analytical solution.
% Run this script in MATLAB R2017b with Optimization Toolbox.
%
% King Fahd University of Petroleum and Minerals (KFUPM)
% Interdisciplinary Research Center for Industrial Nuclear Energy
% Dhahran, Saudi Arabia

% Clear command window, workspace variables, and open figures.
clc;
clear all;
close all;

% Configuration options.
opts = struct();
opts.meshMode = 'uniform'; % Complete repeating patterns; actual N may be larger.
opts.testIndex = 1;       % Choose any test from 1 to 20 for Figure 5.
opts.outputDir = fullfile(pwd,'square_fem_results');
opts.makeFigures = true;
opts.showFigures = true;  % Set false to export without keeping windows open.
opts.saveFig = true;      % Save editable MATLAB figures as well as PNG images.
opts.dpi = 300;

% Use the version next to this script, even if an older folder is on the path.
addpath(fileparts(mfilename('fullpath')),'-begin');

% Run the numerical comparison.
Results = elasticity_square_validation([],opts);
