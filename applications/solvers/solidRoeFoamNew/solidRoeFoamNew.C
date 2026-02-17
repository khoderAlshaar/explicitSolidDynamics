/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2018 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------

License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    solidFoam

Description
    A solid mechanics solver based on a Total Lagrangian mixed formulation
    comprising of conservation laws for linear momentum and deformation
    gradient of the system.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "pointFields.H"
#include "operations.H"
#include "solidModel.H"
#include "mechanics.H"
#include "gradientSchemes.H"
#include "interpolationSchemes.H"
#include "angularMomentum.H"
#include "solidNumericFlux.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "readControls.H"
    #include "createFields.H"

    while (runTime.run())
    {
        mech.time(runTime, deltaT, max(Up_time));

        lm.oldTime();
        F.oldTime();
        x.oldTime();
        xF.oldTime();
        xN.oldTime();

        forAll(RKstages, stage)
        {
            // lm.correctBoundaryConditions();
            // F.correctBoundaryConditions();
            // P.correctBoundaryConditions();
            
            #include "gEqns.H"

            if (RKstages[stage] == 0)
            {
                #include "updateVariables.H"
            }
        }

        lm = 0.5*(lm.oldTime() + lm);
        F = 0.5*(F.oldTime() + F);
        x = 0.5*(x.oldTime() + x);
        xF = 0.5*(xF.oldTime() + xF);
        xN = 0.5*(xN.oldTime() + xN);

        #include "updateVariables.H"

        uN = xN - XN;
        
        if (runTime.outputTime())
        {

            uN.write();

            // u = x - C;
            // u.write();
            // CC.write();

            // p = model.pressure();
            // p.write();

            P.write();

            // F.write();

            sigma = symm((1.0/J)*(P & F.T()));

            sigma.write();
            
            sigmaEq= sqrt((3.0/2.0)*magSqr(dev(sigma)));

            sigmaEq.write();

            // lm.write();
        }

        // runTime.write();


            // const volVectorField diffLm
            // (
            //     "lmDifference", lm - lm.oldTime()
            // );
            
            // const vectorField& diffLmI = diffLm;

            // const scalar L2_lm = Foam::sqrt(gAverage(magSqr(diffLmI)));
//---------------------------------------------------------
        const pointVectorField diffuN
        (
            "uNDifference", uN - uN.oldTime()
        );
        
        const vectorField& diffuNI = diffuN;

        const scalar L2_uN = Foam::sqrt(gAverage(magSqr(diffuNI)));
//---------------------------------------------------------
        const volTensorField diffP
        (
            "PDifference", P - P.oldTime()
        );
        
        const tensorField& diffPI = diffP;

        const scalar L2_P = Foam::sqrt(gAverage(magSqr(diffPI)));

        Info<< "displacement L2 Residual: "
        << L2_uN<< endl
        << "stress L2 Residual: "
        << L2_P<< endl
        // << "linear momentum L2 Residual: "
        // << L2_lm<< endl
        << endl;
        // Info<< "Simulation completed = "
        //     << (runTime.value()/runTime.endTime().value())*100 << "%" << endl;

         Info<< "\n    ExecutionTime = "
             << runTime.elapsedCpuTime()
             << " s\n" << endl;
    }

    Info<< "Total ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

    return 0;
}

// ************************************************************************* //