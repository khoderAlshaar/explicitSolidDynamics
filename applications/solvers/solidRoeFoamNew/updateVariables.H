// Strain measures
H = det(F)*op.invT(F);
J = det(F);

// Wave speeds
mech.correct(Up, Us, F);
Up_time = model.Up()/mech.stretch();

// Constitutive model
model.correct();
P = model.piola();

solidFlux.computeFlux();
// Info << "lm flux (tC)" << flux_lm <<endl;

// Nodal linear momentum
//  N_norm_squared = sqr(mag(N));

//  lmC = (rho_/N_norm_squared) * (solidFlux.FFlux() & N) ;
 lmC = rho_ * (solidFlux.FFlux() & N) ;

//  lmC = (rho_) * (flux_F & N) ;

// C-TOUCH algorithm
// step a

lmR = interpolate.surfaceToVol(lmC);
lmRgrad = grad.localGradient(lmR, lmC);
interpolate.volToPoint(lmR, lmRgrad, lmN);
#include "strongBCs.H"
lmN.correctBoundaryConditions();
// //step d
// // Constrained fluxes
lmC = interpolate.pointToSurface(lmN);

// Info << "lmC after correction" << lmC <<endl;

//updating the flux after correction:
// flux_F = (1/rho_)* (lmC * N);


// Info << "flux_F = (1/rho_)* (lmC * N); updateVariables  " << flux_F - (1/rho_)* (lmC * N)<<endl;