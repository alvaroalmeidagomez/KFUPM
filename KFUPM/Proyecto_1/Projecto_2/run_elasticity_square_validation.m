% Compare two hexagonal meshes and two quadrilateral meshes.
%
% Developed at King Fahd University of Petroleum and Minerals (KFUPM)
% Interdisciplinary Research Center for Industrial Nuclear Energy
% Dhahran, Saudi Arabia
%
% Use MATLAB R2017b with Optimization Toolbox.
% Keep both MATLAB files in the same folder and run this script.
% Enter a whole number greater than 100 when prompted.
%
% The first mesh targets 100 vertices. The second targets your input.
% Exact structured meshes; no vertex movement or edge curvature.
%
% To draw the figures again without solving the problem, run
% elasticity_square_validation('replot') from the same working folder.

clc;
clear all;
close all;

addpath(fileparts(mfilename('fullpath')));

disp('Two-dimensional elasticity on the unit square');
disp('Hexagonal and quadrilateral meshes with target counts 100 and N');
disp('Interior edge display     Straight edges (0% curvature)');
disp('Vertex movement           0% (exact coordinates)');
disp('The bottom side is fixed. The other three sides have prescribed traction.');
disp('Training fields per fit   30 and 50');
disp('Test fields               20 (errors on interior vertices only)');
disp('Displacement noise        0%, 5% and 10%');
disp('Repeats                   1 without noise and 3 per positive noise level');

startTime = tic;
elasticity_square_validation;
elapsedTime = toc(startTime);

fprintf('Elapsed time  %.2f seconds (%.2f minutes)\n', elapsedTime, elapsedTime / 60);