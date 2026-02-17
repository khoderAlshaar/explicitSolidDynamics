Info << "Reading dictionaries ..." << endl;

// Mechanical properties
IOdictionary mechanicalProperties
(
    IOobject
    (
        "mechanicalProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

// Control dictionary
IOdictionary controlDict
(
    IOobject
    (
        "controlDict",
        runTime.system(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

// Finite volume solution dictionary
IOdictionary fvSolution
(
    IOobject
    (
        "fvSolution",
        runTime.system(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);


Info << "Reading data from dictionaries ..." << endl;

// Stabilisation parameter for near incompressibility
const scalar& beta =
    readScalar(fvSolution.lookup("incompressiblilityCoefficient"));

const scalar& tolerance = fvSolution.lookupOrAddDefault<scalar>("tolerance", 1e-6);

Info << "solution tolerance: " << tolerance <<endl;

// Angular momentum conservation
const word& angularMomentumConservation =
#ifdef OPENFOAM_COM
     fvSolution.get<word>("angularMomentumConservation");
#else
     fvSolution.lookup("angularMomentumConservation");
#endif

if
(
    angularMomentumConservation != "yes" && angularMomentumConservation != "no"
)
{
    FatalErrorIn("readControls.H")
        << "Valid type entries are 'yes' or 'no' "
        << "for angularMomentumConservation"
        << abort(FatalError);
}

// Optional linear momentum damping coefficient
const dimensionedScalar dampingCoeff
(
    fvSolution.lookupOrDefault<dimensionedScalar>
    (
        "dampingCoeff",
        dimensionedScalar("0", dimless/dimTime, 0.0)
    )
);

Info<< "dampingCoeff: " << dampingCoeff.value() << endl;