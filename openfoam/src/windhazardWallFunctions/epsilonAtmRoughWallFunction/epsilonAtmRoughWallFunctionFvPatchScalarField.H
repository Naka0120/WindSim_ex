/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2024 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is derived from OpenFOAM (epsilonWallFunctionFvPatchScalarField,
    OpenFOAM-13) and is distributed under the same licence.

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

Class
    Foam::epsilonAtmRoughWallFunctionFvPatchScalarField

Description
    Epsilon wall function consistent with a rough-wall atmospheric boundary
    layer (Richards & Hoxey 1993; Hargreaves & Wright 2007).

    Identical to epsilonWallFunction except that, in the turbulent branch,
    the wall distance y is replaced by (y + z0) in both the wall-cell
    dissipation and the generation term:

        epsilon = Cmu^0.75 k^1.5 / (kappa (y + z0))
        G       = (nut_w + nu_w) |dU/dn| Cmu^0.25 sqrt(k) / (kappa (y + z0))

    so that it matches nutkAtmRoughWallFunction, which uses ln((y + z0)/z0).
    With z0 = 0 (default) it reduces exactly to epsilonWallFunction.

    All wall patches of a case must use this type (the wall-cell master
    logic of the base class only evaluates patches of one wall-function
    type); a mix with epsilonWallFunction is rejected with a fatal error.

Usage
    \verbatim
    ground
    {
        type            epsilonAtmRoughWallFunction;
        z0              uniform 0.05;   // optional, default 0
        value           $internalField;
    }
    \endverbatim

SourceFiles
    epsilonAtmRoughWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef epsilonAtmRoughWallFunctionFvPatchScalarField_H
#define epsilonAtmRoughWallFunctionFvPatchScalarField_H

#include "wallCellWallFunctionFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class momentumTransportModel;

/*---------------------------------------------------------------------------*\
          Class epsilonAtmRoughWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class epsilonAtmRoughWallFunctionFvPatchScalarField
:
    public wallCellWallFunctionFvPatchScalarField
{
private:

    // Private Data

        //- Surface roughness length [m]
        scalarField z0_;

        //- Wall cell turbulence generation values. Master patch only.
        autoPtr<scalarField> wallCellGPtr_;

        //- Wall cell turbulence dissipation values. Master patch only.
        autoPtr<scalarField> wallCellEpsilonPtr_;


    // Private Member Functions

        //- Calculate and return G and epsilon
        Pair<tmp<scalarField>> calculate(const momentumTransportModel&) const;

        //- Calculate the turbulent values in wall cells and apply them
        void updateCoeffsMaster();

        //- Constrain the matrix in the wall cells
        void manipulateMatrixMaster(fvMatrix<scalar>& matrix);


public:

    //- Runtime type information
    TypeName("epsilonAtmRoughWallFunction");


    // Constructors

        epsilonAtmRoughWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        epsilonAtmRoughWallFunctionFvPatchScalarField
        (
            const epsilonAtmRoughWallFunctionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fieldMapper&
        );

        epsilonAtmRoughWallFunctionFvPatchScalarField
        (
            const epsilonAtmRoughWallFunctionFvPatchScalarField&
        ) = delete;

        epsilonAtmRoughWallFunctionFvPatchScalarField
        (
            const epsilonAtmRoughWallFunctionFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new epsilonAtmRoughWallFunctionFvPatchScalarField(*this, iF)
            );
        }


    //- Destructor
    virtual ~epsilonAtmRoughWallFunctionFvPatchScalarField()
    {}


    // Member Functions

        //- Roughness length
        const scalarField& z0() const
        {
            return z0_;
        }

        // Mapping functions

            virtual void map(const fvPatchScalarField&, const fieldMapper&);

            virtual void reset(const fvPatchScalarField&);


        // Evaluation functions

            virtual void updateCoeffs();

            virtual void manipulateMatrix(fvMatrix<scalar>& matrix);


        // I-O

            virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
