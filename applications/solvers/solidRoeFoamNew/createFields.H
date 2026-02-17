Info << "Creating mesh parameters ..." << endl;

// Operations class
operations op(mesh);

// Point mesh
pointMesh pMesh(mesh);

// // Material face area 
const surfaceScalarField& magSf = mesh.magSf();



// Material face area normal vector
const surfaceVectorField& Sf = mesh.Sf();
// Minimum edge length
const dimensionedScalar& h = op.minimumEdgeLength();

// Boundary patches
const polyBoundaryMesh& bm = mesh.boundaryMesh();
const label& symmetricPatchID = bm.findPatchID("symmetric");
const label& symmetricXpatchID = bm.findPatchID("symmetricX");
const label& symmetricYpatchID = bm.findPatchID("symmetricY");
const label& symmetricZpatchID = bm.findPatchID("symmetricZ");

Info << "Creating mesh coordinate fields ..." << endl;

// Material cell center coordinates
const volVectorField& C = mesh.C();

const volVectorField CC
(
    IOobject
    (
        "CC",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    C
);

// Spatial cell center coordinates
volVectorField x
(
    IOobject("x", mesh),
    C
);

// Spatial nodal coordinates
pointVectorField xN
(
    IOobject("xN", mesh),
    pMesh,
    dimensionedVector("xN", dimensionSet(0,1,0,0,0,0,0), vector::zero)
);
#ifdef OPENFOAM_NOT_EXTEND
    xN.primitiveFieldRef() = mesh.points();
#else
    xN.internalField() = mesh.points();
#endif


// Material nodal coordinates
pointVectorField XN = xN;

// Spatial face center coordinates
surfaceVectorField xF = mesh.Cf();


Info << "Creating mesh normal fields ..." << endl;

// Material normals
const surfaceVectorField N = (Sf/mesh.magSf());

// Spatial normals
surfaceVectorField n = N;


Info << "Creating linear momentum fields ..." << endl;

// Cell linear momentum
volVectorField lm
(
    IOobject
    (
        "lm",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("lm", dimensionSet(1,-2,-1,0,0,0,0), vector::zero)
);

// Nodal linear momentum
pointVectorField lmN
(
    IOobject
    (
        "lmN",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    pMesh
);


Info << "Creating strain measure fields ..." << endl;

// Deformation gradient tensor
volTensorField F
(
    IOobject(
        "F",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
        ),
    mesh,
    tensor::I
);


// Cofactor of deformation
volTensorField H
(
    IOobject("H", mesh),
    det(F)*op.invT(F)
);

// Jacobian of deformation
volScalarField J
(
    IOobject("J", mesh),
    det(F)
);



Info << "Creating constitutive model ..." << endl;

// // Solid model class
solidModel model(F, mechanicalProperties);
model.correct();

// // Density
const dimensionedScalar& rho = model.density();

// // Pressure
volScalarField p = model.pressure();

// First Piola Kirchhoff stress tensor
volTensorField P = model.piola();




// volSymmTensorField sigma = symm((1.0/J)*(P & F.T()));

volSymmTensorField sigma
(
    "sigma", symm((1.0/J)*(P & F.T()))
);

volScalarField sigmaEq
(
    "sigmaEq", sqrt((3.0/2.0)*magSqr(dev(sigma)))
);


// Info << "Creating fields for wave speeds ..." << endl;

// Continuum mechanics class
mechanics mech(F, controlDict);

// Longitudinal wave speed
volScalarField Up
(
    IOobject("Up", mesh),
    mesh,
    model.Up()/beta           //?what is this beta? it's compressibility
);

// Shear wave speed
volScalarField Us
(
    IOobject ("Us", mesh),
    mesh,
    model.Us()*beta
);

mech.correct(Up, Us, F);

// Wave speed for time increment
volScalarField Up_time = (model.Up()/mech.stretch());

Info << "Creating fields for gradient ..." << endl;

// Gradient class
gradientSchemes grad(mesh,runTime);


 //boundary firelds
Info << "Creating fields for riemann solver ..." << endl;

// Create numeric flux
solidNumericFlux solidFlux
(
    mesh,
    lm,
    lmN,
    F,
    P,
    model,
    op,
    mech,
    grad
);

solidFlux.computeFlux();



surfaceVectorField lmC
(
    IOobject("lmC", mesh),
    mesh,
    dimensionedVector("lmC", dimensionSet(1 ,-2 ,-1 ,0 ,0 ,0 ,0), vector::zero)
);

surfaceScalarField rho_
(
    IOobject("rho_", mesh),
    mesh,
    model.density()
);

// lmC = (rho_/N_norm_squared) * (solidFlux.FFlux() & N) ;
lmC = rho_ * (solidFlux.FFlux() & N) ;
// Constrained class
interpolationSchemes interpolate(mesh);

// Cell averaged linear momentum
volVectorField lmR = interpolate.surfaceToVol(lmC);

// Local gradient of cell averaged linear momentum
volTensorField lmRgrad = grad.localGradient(lmR, lmC);

// Constrained fluxes
interpolate.volToPoint(lmR, lmRgrad, lmN);
#include "strongBCs.H"
lmN.correctBoundaryConditions();
lmC = interpolate.pointToSurface(lmN);

//updating the flux after correction:
surfaceTensorField flux_F = (1/rho_)* (lmC * N);



Info << "Creating fields for angular momentum ..." << endl;

// Angular momentum class
angularMomentum am(mesh, mechanicalProperties);

// RHS of linear momentum equation
volVectorField rhsLm
(
    IOobject("rhsLm", mesh),
    mesh,
    dimensionedVector("rhsLm", dimensionSet(1,-2,-2,0,0,0,0), vector::zero)
);

// RHS of linear momentum equation (stage 1)
volVectorField rhsLm1 = rhsLm;

// RHS of angular momentum equation
volVectorField rhsAm
(
    IOobject("rhsAm", mesh),
    mesh,
    dimensionedVector("rhsAm", dimensionSet(1,-1,-2,0,0,0,0), vector::zero)
);

Info << "Creating fields for post-processing ..." << endl;

// Nodal displacements
pointVectorField uN
(
    IOobject
    (
        "uN",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    pMesh,
    dimensionedVector("uN", dimLength, vector::zero)
);
// uN.write();

volVectorField u
(
    IOobject
    (
        "u",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("u", dimLength, vector::zero)
);
// u.write();


Info << "Creating variables for time ..." << endl;

// Time increment
dimensionedScalar deltaT("deltaT", dimTime, runTime.deltaTValue());

// Runge-Kutta stage
scalarList RKstages(2);
RKstages[0] = 0;
RKstages[1] = 1;


Info << "Printing data ..." << endl;

// Print material properties
model.printMaterialProperties();


// Print global linear and angular momentum
am.printGlobalMomentum(lm,x);

// Print centroid of geometry
mech.printCentroid();

