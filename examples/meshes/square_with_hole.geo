// The unit square with a circular hole. To create the two mesh files:
//   gmsh -2 -format msh41 square_with_hole.geo -o square_with_hole.msh
//   gmsh -2 square_with_hole.geo -o square_with_hole.vtk
h = 0.06;
Point(1) = {0, 0, 0, h};
Point(2) = {1, 0, 0, h};
Point(3) = {1, 1, 0, h};
Point(4) = {0, 1, 0, h};
Point(5) = {0.5, 0.5, 0, h};
Point(6) = {0.7, 0.5, 0, h};
Point(7) = {0.3, 0.5, 0, h};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Circle(5) = {6, 5, 7};
Circle(6) = {7, 5, 6};
Curve Loop(1) = {1, 2, 3, 4};
Curve Loop(2) = {5, 6};
Plane Surface(1) = {1, 2};
