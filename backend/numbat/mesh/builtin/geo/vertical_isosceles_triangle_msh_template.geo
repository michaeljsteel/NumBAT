// Mirror-symmetric isosceles triangle and surrounding rectangular domain.
Mesh.MshFileVersion = 2.2;

dx_in_nm = 1000.0;
dy_in_nm = 1000.0;
base_width = 600.0;
peak_height = 400.0;
lc = 0.1;
lc_refine_1 = lc/1.0;
lc_refine_2 = lc/1.0;

scale = 1.0/dx_in_nm;
boxy = dy_in_nm*scale;
bw = base_width*scale;
ph = peak_height*scale;

Point(1) = {-0.5,  boxy/2, 0, lc};
Point(2) = {0,     boxy/2, 0, lc};
Point(3) = {0.5,   boxy/2, 0, lc};
Point(4) = {-0.5, -ph/2,   0, lc};
Point(5) = {-bw/2, -ph/2,  0, lc_refine_1};
Point(6) = {0,     -ph/2,  0, lc_refine_1};
Point(7) = {bw/2,  -ph/2,  0, lc_refine_1};
Point(8) = {0.5,   -ph/2,  0, lc};
Point(9) = {0,      ph/2,  0, lc_refine_2};
Point(10) = {-0.5, -boxy/2, 0, lc};
Point(11) = {0,    -boxy/2, 0, lc};
Point(12) = {0.5,  -boxy/2, 0, lc};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 8};
Line(4) = {8, 12};
Line(5) = {12, 11};
Line(6) = {11, 10};
Line(7) = {10, 4};
Line(8) = {4, 1};
Line(9) = {4, 5};
Line(10) = {5, 6};
Line(11) = {6, 7};
Line(12) = {7, 8};
Line(13) = {5, 9};
Line(14) = {9, 7};
Line(15) = {9, 2};
Line(16) = {6, 9};
Line(17) = {11, 6};

Curve Loop(21) = {-8, 9, 13, 15, -1};
Plane Surface(21) = {21};
Curve Loop(22) = {-15, 14, 12, -3, -2};
Plane Surface(22) = {22};
Curve Loop(23) = {10, 16, -13};
Plane Surface(23) = {23};
Curve Loop(24) = {11, -14, -16};
Plane Surface(24) = {24};
Curve Loop(25) = {-7, -6, 17, -10, -9};
Plane Surface(25) = {25};
Curve Loop(26) = {-11, -17, -5, -4, -12};
Plane Surface(26) = {26};

Periodic Surface {22} = {21} Affine {-1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
Periodic Surface {24} = {23} Affine {-1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
Periodic Surface {26} = {25} Affine {-1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
// The core copy needs reversal; the background copies already have positive orientation.
ReverseMesh Surface {24};

Physical Line(1) = {1, 2};
Physical Line(2) = {3, 4};
Physical Line(3) = {5, 6};
Physical Line(4) = {7, 8};
Physical Surface(1) = {21, 22, 25, 26};
Physical Surface(2) = {23, 24};
