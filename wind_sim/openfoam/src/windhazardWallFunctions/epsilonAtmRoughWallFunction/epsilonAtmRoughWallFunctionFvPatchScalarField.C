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

    Modifications (windhazard project, 2026): wall distance y replaced by
    (y + z0) in the turbulent-branch epsilon and G; z0 entry added.

\*---------------------------------------------------------------------------*/

#include "epsilonAtmRoughWallFunctionFvPatchScalarField.H"
#include "nutWallFunctionFvPatchScalarField.H"
#include "momentumTransportModel.H"
#include "fvMatrix.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::Pair<Foam::tmp<Foam::scalarField>>
Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::calculate
(
    const momentumTransportModel& mtm
) const
{
    const label patchi = patch().index();

    const nutWallFunctionFvPatchScalarField& nutw =
        nutWallFunctionFvPatchScalarField::nutw(mtm, patchi);

    const scalarField& y = mtm.yb()[patchi];

    const tmp<scalarField> tnuw = mtm.nu(patchi);
    const scalarField& nuw = tnuw();

    const tmp<volScalarField> tk = mtm.k();
    const volScalarField& k = tk();

    const fvPatchVectorField& Uw = mtm.U().boundaryField()[patchi];

    const scalarField magGradUw(mag(Uw.snGrad()));

    const scalar Cmu25 = pow025(nutw.Cmu());
    const scalar Cmu75 = pow(nutw.Cmu(), 0.75);

    Pair<tmp<scalarField>> GandEpsilon
    (
        tmp<scalarField>(new scalarField(patch().size())),
        tmp<scalarField>(new scalarField(patch().size()))
    );
    scalarField& G = GandEpsilon.first().ref();
    scalarField& epsilon  = GandEpsilon.second().ref();

    forAll(nutw, facei)
    {
        const label celli = patch().faceCells()[facei];

        const scalar yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];

        if (yPlus > nutw.yPlusLam())
        {
            // Rough-wall ABL consistency: distance measured from the
            // aerodynamic origin, i.e. y + z0 (Hargreaves & Wright 2007)
            const scalar yEff = y[facei] + z0_[facei];

            G[facei] =
                (nutw[facei] + nuw[facei])
               *magGradUw[facei]
               *Cmu25*sqrt(k[celli])
              /(nutw.kappa()*yEff);

            epsilon[facei] =
                Cmu75*k[celli]*sqrt(k[celli])/(nutw.kappa()*yEff);
        }
        else
        {
            G[facei] = 0;

            epsilon[facei] = 2*k[celli]*nuw[facei]/sqr(y[facei]);
        }
    }

    return GandEpsilon;
}


void Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::updateCoeffsMaster()
{
    if (patch().index() != masterPatchIndex())
    {
        return;
    }

    const momentumTransportModel& mtm =
        db().lookupType<momentumTransportModel>(internalField().group());

    VolInternalField<scalar>& G =
        db().lookupObjectRef<VolInternalField<scalar>>(mtm.GName());
    volScalarField& epsilon =
        const_cast<volScalarField&>
        (
            static_cast<const volScalarField&>
            (
                internalField()
            )
        );

    const volScalarField::Boundary& epsilonBf = epsilon.boundaryField();

    mtm.yb();

    PtrList<scalarField> Gpfs(epsilonBf.size());
    PtrList<scalarField> epsilonPfs(epsilonBf.size());
    forAll(epsilonBf, patchi)
    {
        if (isA<epsilonAtmRoughWallFunctionFvPatchScalarField>(epsilonBf[patchi]))
        {
            const epsilonAtmRoughWallFunctionFvPatchScalarField& epsilonPf =
                refCast<const epsilonAtmRoughWallFunctionFvPatchScalarField>
                (epsilonBf[patchi]);

            Pair<tmp<scalarField>> GandEpsilon = epsilonPf.calculate(mtm);

            Gpfs.set(patchi, GandEpsilon.first().ptr());
            epsilonPfs.set(patchi, GandEpsilon.second().ptr());
        }
        else if (isA<wallCellWallFunctionFvPatchScalarField>(epsilonBf[patchi]))
        {
            // The base-class master logic covers all wall-cell wall functions;
            // a patch of another type would silently get no wall treatment.
            FatalErrorInFunction
                << "Patch " << epsilonBf[patchi].patch().name()
                << " uses " << epsilonBf[patchi].type()
                << ". All epsilon wall patches must use "
                << typeName << " (set z0 0 on smooth walls)."
                << exit(FatalError);
        }
    }

    wallCellGPtr_.reset(patchFieldsToWallCellField(Gpfs).ptr());
    wallCellEpsilonPtr_.reset(patchFieldsToWallCellField(epsilonPfs).ptr());

    UIndirectList<scalar>(G, wallCells()) =
        (1 - wallCellFraction())*scalarField(G, wallCells())
      + wallCellFraction()*wallCellGPtr_();
    UIndirectList<scalar>(epsilon, wallCells()) =
        (1 - wallCellFraction())*scalarField(epsilon, wallCells())
      + wallCellFraction()*wallCellEpsilonPtr_();
}


void Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::manipulateMatrixMaster
(
    fvMatrix<scalar>& matrix
)
{
    if (patch().index() != masterPatchIndex())
    {
        return;
    }

    matrix.setValues(wallCells(), wallCellEpsilonPtr_(), wallCellFraction());
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::
epsilonAtmRoughWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    wallCellWallFunctionFvPatchScalarField(p, iF, dict),
    z0_
    (
        dict.found("z0")
      ? scalarField("z0", dimLength, dict, p.size())
      : scalarField(p.size(), 0.0)
    ),
    wallCellGPtr_(nullptr),
    wallCellEpsilonPtr_(nullptr)
{
    if (min(z0_) < 0)
    {
        FatalIOErrorInFunction(dict)
            << "z0 must be >= 0 on patch " << p.name()
            << exit(FatalIOError);
    }
}


Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::
epsilonAtmRoughWallFunctionFvPatchScalarField
(
    const epsilonAtmRoughWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fieldMapper& mapper
)
:
    wallCellWallFunctionFvPatchScalarField(ptf, p, iF, mapper),
    z0_(mapper(ptf.z0_)),
    wallCellGPtr_(nullptr),
    wallCellEpsilonPtr_(nullptr)
{}


Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::
epsilonAtmRoughWallFunctionFvPatchScalarField
(
    const epsilonAtmRoughWallFunctionFvPatchScalarField& ewfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    wallCellWallFunctionFvPatchScalarField(ewfpsf, iF),
    z0_(ewfpsf.z0_),
    wallCellGPtr_(nullptr),
    wallCellEpsilonPtr_(nullptr)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::map
(
    const fvPatchScalarField& ptf,
    const fieldMapper& mapper
)
{
    wallCellWallFunctionFvPatchScalarField::map(ptf, mapper);

    const epsilonAtmRoughWallFunctionFvPatchScalarField& eptf =
        refCast<const epsilonAtmRoughWallFunctionFvPatchScalarField>(ptf);
    mapper(z0_, eptf.z0_);

    wallCellGPtr_.clear();
    wallCellEpsilonPtr_.clear();
}


void Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::reset
(
    const fvPatchScalarField& ptf
)
{
    wallCellWallFunctionFvPatchScalarField::reset(ptf);

    const epsilonAtmRoughWallFunctionFvPatchScalarField& eptf =
        refCast<const epsilonAtmRoughWallFunctionFvPatchScalarField>(ptf);
    z0_.reset(eptf.z0_);

    wallCellGPtr_.clear();
    wallCellEpsilonPtr_.clear();
}


void Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    initMaster();

    updateCoeffsMaster();

    operator==(patchInternalField());

    fvPatchScalarField::updateCoeffs();
}


void Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::manipulateMatrix
(
    fvMatrix<scalar>& matrix
)
{
    if (manipulatedMatrix())
    {
        return;
    }

    if (masterPatchIndex() == -1)
    {
        FatalErrorInFunction
            << "updateCoeffs must be called before manipulateMatrix"
            << exit(FatalError);
    }

    manipulateMatrixMaster(matrix);

    fvPatchScalarField::manipulateMatrix(matrix);
}


void Foam::epsilonAtmRoughWallFunctionFvPatchScalarField::write
(
    Ostream& os
) const
{
    fvPatchField<scalar>::write(os);
    writeEntry(os, "z0", z0_);
    writeEntry(os, "value", *this);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        epsilonAtmRoughWallFunctionFvPatchScalarField
    );
}


// ************************************************************************* //
