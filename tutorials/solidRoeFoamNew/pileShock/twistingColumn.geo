// Number of cells
c = 4;      // 384 cells
//c = 8;    // 3072 cells
//c = 16;   // 24576 cells
//c = 32;   // 196608 cells

// Lengths
lx = 10;
ly = 1;
lz = 1;

// Number of cells
cx = 100;
cy = 10;
cz = 10;


Point(1) = {0, 0, 0};

Extrude {lx,0,0} {
     Point{1}; Layers{cx}; Recombine;
}

Extrude {0,ly,0} {
     Line{1}; Layers{cy}; Recombine;
}

Extrude {0,0,lz} {
     Surface{5}; Layers{cz}; Recombine;
}

// Definition of surfaces for boundary conditions
Physical Surface("top") = {22};
Physical Surface("sides") = {27,5};
Physical Surface("left") = {26};
Physical Surface("right") = {18};
Physical Surface("bottom") = {14};

// Definition of a volume
Physical Volume("volume") = {1};
