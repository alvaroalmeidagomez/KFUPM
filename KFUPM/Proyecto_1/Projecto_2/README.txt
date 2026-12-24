ACKNOWLEDGMENTS
===============

The authors gratefully acknowledge King Fahd University of Petroleum and
Minerals (KFUPM) and the Interdisciplinary Research Center for Industrial
Nuclear Energy (IRC-INE), Dhahran, Saudi Arabia, for their support.

MATLAB CODE: TWO-DIMENSIONAL LINEAR ELASTICITY
============================================

This repository contains MATLAB implementations for the numerical study
of discrete linear elasticity on the unit square [0,1] x [0,1].

FOLDER ORGANIZATION
-------------------

Folder_1
    Contains the MATLAB files for the diagonal and Cartesian meshes.

Folder_2
    Contains the MATLAB files for the hexagonal triangular mesh and the
    circular quadrilateral mesh centered at (0.5, 0.5).

Both folders contain independent implementations of the numerical
experiments using their respective cell complexes.

SOFTWARE REQUIREMENTS AND EXECUTION
-----------------------------------

The code targets MATLAB R2017b and requires Optimization Toolbox.
Open the desired folder in MATLAB and run:

    run_elasticity_square_validation

Enter an integer greater than 100 when prompted. This number specifies
the target vertex count for the refined meshes. The actual number of
vertices depends on the mesh geometry.

The displacement prediction errors are evaluated exclusively at interior
vertices of the unit square.
