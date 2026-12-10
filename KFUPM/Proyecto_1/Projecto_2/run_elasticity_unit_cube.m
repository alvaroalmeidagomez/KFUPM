clear; clc; close all;
N = input('Total number of vertices [343]: ');
if isempty(N), N = 343; end
opts = struct('noise',[0 .01 .1 .5 1 2 5 10], ...
    'counts',[1 10 20 30 40 50], 'replicates',5, ...
    'beta',20,'alpha',.99,'seed',42,'output','cube_corner_boundary20_results');
% Set replicates to 30 for the publication study.
results = elasticity_unit_cube(N,opts);
