/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.1
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of foam-extend.

    foam-extend is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    foam-extend is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with foam-extend.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::basicNumericFlux

Description
    Base class for runtime-selectable flux and limiters

Author
    Henrik Rusche

SourceFiles
    basicNumericFlux.C
    newBasicNumericFlux.C

\*---------------------------------------------------------------------------*/

#ifndef basicNumericFlux_H
#define basicNumericFlux_H

#include "fvMesh.H"
#include "volFields.H"
#include "runTimeSelectionTables.H"


#include "solidModel.H" //! to be changed with solidModel to work with solids4Foam
#include "mechanics.H"
#include "operations.H"
#include "gradientSchemes.H"
#include "interpolationSchemes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class basicNumericFlux Declaration
\*---------------------------------------------------------------------------*/

class basicNumericFlux
{
    // Private data

        //- Reference to mesh
        const fvMesh& mesh_;


protected:

    // Protected member functions

        //- Construct as copy (not implemented)
        basicNumericFlux(const basicNumericFlux&);


public:

    //- Runtime type information
    TypeName("basicNumericFlux");


    //- Declare run-time constructor selection table

    declareRunTimeSelectionTable
    (
        autoPtr,
        basicNumericFlux,
        state,
        (
            const volVectorField& lm,
            const pointVectorField& lmN,
            const volTensorField& F,
            const volTensorField& P,
            solidModel& model,
            operations& op,
            mechanics& mech
        ),
        (lm, lmN, F, model, op, mech )
    );


    // Constructors

        //- Construct from components
        basicNumericFlux
        (
            const fvMesh& mesh
        );


    //- Selector
    static autoPtr<basicNumericFlux> New
    (
        const volVectorField& lm,
        const pointVectorField& lmN,
        const volTensorField& F,
        const volTensorField& P,
        solidModel& model,
        operations& op,
        mechanics& mech
    );


    //- Destructor
    virtual ~basicNumericFlux();


    // Member functions

        //- Return mesh reference
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        // Return fluxes

            //- Return density flux
            virtual const surfaceScalarField& lmFlux() const = 0;

            //- Return velocity flux
            virtual const surfaceVectorField& FFlux() const = 0;

        //                 //- Return mesh flux



        // Update fluxes based on current state

            //- Compute flux
            virtual void computeFlux() = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
