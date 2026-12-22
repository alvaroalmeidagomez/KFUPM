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
% The first mesh of each type has 100 vertices. The second has exactly
% the number you enter. Each vertex moves by at most 10% of its shortest
% edge. The four corners stay fixed.
%
% To draw the figures again without solving the problem, run
% elasticity_square_validation('replot') from the same working folder.

addpath(fileparts(mfilename('fullpath')));

disp('Two-dimensional elasticity on the unit square');
disp('Hexagonal and quadrilateral meshes with 100 and N vertices');
disp('Vertex movement           Up to 10% of the shortest local edge');
disp('The bottom side is fixed. The other three sides have prescribed traction.');
disp('Training fields per fit   30 and 50');
disp('Test fields               20');
disp('Displacement noise        0%, 5% and 10%');
disp('Repeats                   1 without noise and 3 per positive noise level');

startTime = tic;
elasticity_square_validation;
elapsedTime = toc(startTime);
fprintf('Elapsed time  %.2f seconds (%.2f minutes)\n', elapsedTime, elapsedTime / 60);
