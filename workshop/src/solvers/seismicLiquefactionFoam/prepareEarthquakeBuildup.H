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
    Calcul de l'accumulation de pression interstitielle sous chargement sismique

Auteur
    Ain tomar jihane
    Nachat mariem
\*---------------------------------------------------------------------------*/

Info << "Calculating earthquake-induced pore pressure buildup" << endl;

scalar CSR = 0.65 * (PGA / 9.81) * (1.0);
scalar CRR = 0.1;
scalar factorOfSafety = CRR / CSR;

volScalarField shearStress = sigmaD.component(tensor::XY);
volScalarField effectiveStress = (sigmaD.component(tensor::XX) +
                                   sigmaD.component(tensor::YY) +
                                   sigmaD.component(tensor::ZZ)) / 3.0;

effectiveStress = max(effectiveStress, dimensionedScalar("small", dimPressure, 1e-6));

volScalarField stressRatio = mag(shearStress) / effectiveStress;

scalar C1 = 0.5;

// CORRECTION FINALE : dimFactor = kg/(m²·s) pour obtenir Pa/s
// m/s² * kg/(m²·s) = kg/(m·s³) = Pa/s
dimensionedScalar dimFactor
(
    "dimFactor",
    dimensionSet(1, -2, -1, 0, 0, 0, 0),  // kg/(m²·s)
    1.0
);

volScalarField pressureGenerationRate = C1 * stressRatio * mag(seismicAccelerationMagnitude) * dimFactor;

volScalarField deltaPE = pressureGenerationRate * runTime.deltaT();

pE += deltaPE;
pE = min(pE, effectiveStress);

volScalarField f = pressureGenerationRate;

volScalarField ru = pE / effectiveStress;
volScalarField liquefiedZone = pos(ru - 0.95);

if (runTime.outputTime())
{
    ru.write();
    liquefiedZone.write();

    Info << "Maximum ru: " << max(ru).value() << endl;
    Info << "Liquefied zone volume: " << sum(liquefiedZone * mesh.V()).value() << " m³" << endl;
}

Info << "Pore pressure ratio range: "
     << min(ru).value() << " to " << max(ru).value() << endl;

if (max(ru).value() > 0.95)
{
    Info << "*** LIQUEFACTION OCCURRING! ***" << endl;
}

// ************************************************************************* //
