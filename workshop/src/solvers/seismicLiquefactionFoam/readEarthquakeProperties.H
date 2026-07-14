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
    Lecture des propriétés du séisme

Auteur
    Ain tomar jihane
    Nachat mariem
\*---------------------------------------------------------------------------*/

IOdictionary earthquakeProperties
(
    IOobject
    (
        "earthquakeProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

fileName accelFile = fileName(earthquakeProperties.lookup("accelerogramFile"));
vector seismicDirection = vector(earthquakeProperties.lookup("seismicDirection"));
scalar scaleFactor = readScalar(earthquakeProperties.lookup("scaleFactor"));
scalar earthquakeStartTime = readScalar(earthquakeProperties.lookup("startTime"));
scalar earthquakeEndTime = readScalar(earthquakeProperties.lookup("endTime"));
scalar PGA = readScalar(earthquakeProperties.lookup("PGA"));

word interpolationMethod = "linear";
if (earthquakeProperties.found("interpolationMethod"))
{
    interpolationMethod = word(earthquakeProperties.lookup("interpolationMethod"));
}

if (!isFile(accelFile))
{
    FatalErrorIn("readEarthquakeProperties.H")
        << "Accelerogram file not found: " << accelFile
        << abort(FatalError);
}

if (earthquakeEndTime <= earthquakeStartTime)
{
    WarningIn("readEarthquakeProperties.H")
        << "Invalid earthquake time interval: startTime = " << earthquakeStartTime
        << " s, endTime = " << earthquakeEndTime << " s"
        << endl;
}

if (scaleFactor <= 0.0)
{
    WarningIn("readEarthquakeProperties.H")
        << "Scale factor is " << scaleFactor
        << ". Using scaleFactor = 1.0"
        << endl;
    scaleFactor = 1.0;
}

scalar dirMag = mag(seismicDirection);
if (mag(dirMag - 1.0) > 1e-6 && dirMag > 1e-6)
{
    WarningIn("readEarthquakeProperties.H")
        << "Seismic direction is not a unit vector: " << seismicDirection
        << ". Normalizing to: " << seismicDirection / dirMag
        << endl;
    seismicDirection /= dirMag;
}
else if (dirMag < 1e-6)
{
    WarningIn("readEarthquakeProperties.H")
        << "Seismic direction vector is zero. Using default (1 0 0)"
        << endl;
    seismicDirection = vector(1, 0, 0);
}

if (interpolationMethod != "linear" && interpolationMethod != "nearest")
{
    WarningIn("readEarthquakeProperties.H")
        << "Unknown interpolation method: " << interpolationMethod
        << ". Using 'linear'"
        << endl;
    interpolationMethod = "linear";
}

Info << "========================================" << endl;
Info << "EARTHQUAKE PROPERTIES" << endl;
Info << "========================================" << endl;
Info << "Accelerogram file    : " << accelFile << endl;
Info << "Direction            : " << seismicDirection << endl;
Info << "Scale factor         : " << scaleFactor << endl;
Info << "Time interval        : " << earthquakeStartTime
     << " to " << earthquakeEndTime << " s" << endl;
Info << "PGA                  : " << PGA << " m/s²" << endl;
Info << "Interpolation method : " << interpolationMethod << endl;
Info << "========================================\n" << endl;

DynamicList<scalar> timeAccelList;
DynamicList<scalar> accelValuesList;

// ************************************************************************* //
