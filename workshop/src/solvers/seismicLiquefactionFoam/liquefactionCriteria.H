/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2010 OpenCFD Ltd.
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

Description
    Évaluation des critères de liquéfaction

Auteur
    Ain tomar jihane
    Nachat mariem
\*---------------------------------------------------------------------------*/

volScalarField momentaryLiquefaction = pos(p - effectiveStress);

volScalarField residualLiquefaction = pos(ru - 0.95);

volScalarField cyclicShearStrain = mag(gradU.component(tensor::XY) +
                                        gradU.component(tensor::YX));

volScalarField cyclicLiquefaction = pos(cyclicShearStrain - 0.05);

volScalarField LPI
(
    IOobject
    (
        "LPI",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

if (mesh.foundObject<volVectorField>("C"))
{
    const volVectorField& C = mesh.lookupObject<volVectorField>("C");

    volScalarField depth = -C.component(vector::Z);

    forAll(LPI, cellI)
    {
        if (depth[cellI] < 20.0)
        {
            scalar FL = factorOfSafety;
            if (FL < 1.0)
            {
                LPI[cellI] += (1.0 - FL) * 0.1;
            }
        }
    }
}

volScalarField permanentDisplacement = mag(U);

if (runTime.outputTime())
{
    momentaryLiquefaction.write();
    residualLiquefaction.write();
    cyclicLiquefaction.write();
    LPI.write();
    permanentDisplacement.write();

    Info << "\nLiquefaction Criteria:" << endl;
    Info << "  Momentary liquefaction: "
         << sum(momentaryLiquefaction * mesh.V()).value() / sum(mesh.V()).value() * 100
         << "% of volume" << endl;
    Info << "  Residual liquefaction: "
         << sum(residualLiquefaction * mesh.V()).value() / sum(mesh.V()).value() * 100
         << "% of volume" << endl;
    Info << "  Maximum ru: " << max(ru).value() << endl;
    Info << "  Max displacement: " << max(permanentDisplacement).value() << " m" << endl;
}

// ************************************************************************* //
