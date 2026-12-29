% Compare numerical and analytical displacement fields in MATLAB R2017b.
% The inverse problem uses Optimization Toolbox (quadprog).
% King Fahd University of Petroleum and Minerals (KFUPM)
% Interdisciplinary Research Center for Industrial Nuclear Energy
% Dhahran, Saudi Arabia

clc;
clear all;
close all;

projectDir = fileparts(mfilename('fullpath'));
addpath(projectDir,'-begin');
opts = struct();
opts.meshMode = 'uniform';   % Complete patterns may exceed the target counts.
opts.testIndex = 1;          % Select a test from 1 to 20 for the detailed comparison.
opts.outputDir = fullfile(projectDir,'Folder_2');
opts.makeFigures = true;     % Export main and appendix figures.
opts.showFigures = true;     % Display the mesh overview and the four displacement figures.
opts.saveFig = true;         % Save editable FIG files as well as PNG images.
opts.dpi = 300;

% Enter 50000 at the prompt to repeat the resolutions in the paper.
% Replace [] with a numerical target to skip the prompt.
Results = elasticity_square_validation([],opts);

% To select another test later, change testIndex and replace the line above by
% Results = elasticity_square_validation('replot',opts);
% The input file for that mode is Folder_2/results.mat.
