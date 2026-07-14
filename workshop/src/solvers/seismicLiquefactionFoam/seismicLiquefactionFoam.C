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

Application
    seismicLiquefactionFoam

Description
    Transient segregated finite-volume solver for earthquake-induced liquefaction
    of saturated soils. This solver is based on the Biot consolidation equations
    with inertial terms and seismic loading.

Author
    Ain tomar jihane
    Nachat mariem

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "zeroGradientFvPatchFields.H"
#include "uniformDimensionedFields.H"
#include "IFstream.H"

// ========================================================================
// FONCTION D'INTERPOLATION DE L'ACCÉLÉROGRAMME
// ========================================================================
scalar interpolateAcceleration
(
    scalar currentTime,
    const List<scalar>& timeAccel,
    const List<scalar>& accelValues
)
{
    if (currentTime < timeAccel[0] || currentTime > timeAccel[timeAccel.size()-1])
    {
        return 0.0;
    }

    label iLow = 0;
    label iHigh = timeAccel.size() - 1;

    while (iHigh - iLow > 1)
    {
        label iMid = (iLow + iHigh) / 2;
        if (timeAccel[iMid] <= currentTime)
        {
            iLow = iMid;
        }
        else
        {
            iHigh = iMid;
        }
    }

    scalar t1 = timeAccel[iLow];
    scalar t2 = timeAccel[iHigh];
    scalar a1 = accelValues[iLow];
    scalar a2 = accelValues[iHigh];

    if (t2 - t1 < SMALL)
    {
        return a1;
    }

    return a1 + (a2 - a1) * (currentTime - t1) / (t2 - t1);
}
// ========================================================================

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "readMaterialProperties.H"
    #include "readPoroElasticControls.H"
    #include "createFields.H"
    #include "readEarthquakeProperties.H"
    #include "readAccelerogram.H"

    scalarField pEHistory(mesh.nCells(), 0.0);
    scalarField shearStrainHistory(mesh.nCells(), 0.0);

    Info<< "\nCalculating seismic-induced liquefaction\n" << endl;
    Info<< "Accelerogram file: " << accelFile << endl;
    Info<< "Number of acceleration points: " << timeAccel.size() << endl;

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.value() << " s" << nl << endl;

        // CALCUL DE L'ACCÉLÉRATION SISMIQUE
        scalar currentTime = runTime.value();
        scalar currentAcceleration = 0.0;

        if (currentTime >= earthquakeStartTime && currentTime <= earthquakeEndTime)
        {
            currentAcceleration = interpolateAcceleration
            (
                currentTime,
                timeAccel,
                accelValues
            );
            currentAcceleration *= scaleFactor;
        }

        seismicAcceleration.value() = seismicDirection * currentAcceleration;
        seismicAccelerationMagnitude.value() = currentAcceleration;

        if (runTime.outputTime())
        {
            Info << "Seismic acceleration at t = " << currentTime << " s: "
                 << currentAcceleration << " m/s²" << endl;
        }

        #include "readPoroElasticControls.H"

        int iCorr = 0;
        scalar UResidual = 1.0e10;
        scalar pResidual = 1.0e10;
        scalar residual = 1.0e10;

        do
        {
            Info << "iCorr = " << iCorr << endl;

            U.storePrevIter();
            p.storePrevIter();

            // ÉQUATION DE PRESSION
            fvScalarMatrix pEqn
            (
                fvm::ddt(p)
                ==
                fvm::laplacian(Dp, p)
                - fvc::div(fvc::ddt(Dp2, U))
            );

            pEqn.relax();
            pResidual = pEqn.solve().initialResidual();
            p.relax();

            // ==============================================================
            // ÉQUATION DU DÉPLACEMENT - SANS TERME D'INERTIE
            // (Pour tester, on garde uniquement le chargement sismique)
            // ==============================================================
            fvVectorMatrix UEqn
            (
                - fvm::laplacian(2*mu + lambda, U, "laplacian(DD,U)")
                - divSigmaExp
                ==
                - fvc::grad(p)
                + rho * seismicAcceleration
            );

            UEqn.relax();
            UResidual = UEqn.solve().initialResidual();
            U.relax();

            gradU = fvc::grad(U);
            sigmaD = mu * twoSymm(gradU) + (lambda * I) * tr(gradU);
            divSigmaExp = fvc::div(sigmaD - (2*mu + lambda) * gradU, "div(sigmaD)");

            residual = max(pResidual, UResidual);

        } while (residual > convergenceTolerance && ++iCorr < nCorr);

        Info << "Number of iterations = " << iCorr << endl;
        Info << "Residual: p = " << pResidual << ", U = " << UResidual << endl;

        #include "calculateStress.H"
        #include "prepareEarthquakeBuildup.H"

        // ÉQUATION DE L'EXCÈS DE PRESSION INTERSTITIELLE
        fvScalarMatrix pEEqn
        (
            fvm::ddt(pE)
            ==
            fvm::laplacian(cv, pE)
            + f
        );
        pEEqn.solve();

        #include "liquefactionCriteria.H"

        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //
