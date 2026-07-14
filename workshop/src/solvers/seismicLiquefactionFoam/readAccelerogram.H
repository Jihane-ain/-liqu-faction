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
    Lecture de l'accélérogramme depuis un fichier

Auteur
    Ain tomar jihane
    Nachat mariem
\*---------------------------------------------------------------------------*/

Info << "Reading accelerogram from file: " << accelFile << endl;

IFstream accelFileStream(accelFile);

if (!accelFileStream.good())
{
    FatalErrorIn("readAccelerogram.H")
        << "Cannot open accelerogram file: " << accelFile
        << abort(FatalError);
}

scalar t, a;
string line;

// Lecture du fichier ligne par ligne
while (accelFileStream.good() && accelFileStream.getLine(line))
{
    // Ignorer les lignes vides
    if (line.empty())
    {
        continue;
    }
    
    // Ignorer les commentaires
    if (line[0] == '#')
    {
        continue;
    }
    
    // Ignorer les lignes d'en-tête (commençant par une lettre)
    if (isalpha(line[0]))
    {
        continue;
    }
    
    // Essayer de lire les données
    std::istringstream iss(line);
    if (iss >> t >> a)
    {
        timeAccelList.append(t);
        accelValuesList.append(a);
    }
}

List<scalar> timeAccel(timeAccelList.size());
List<scalar> accelValues(timeAccelList.size());

forAll(timeAccel, i)
{
    timeAccel[i] = timeAccelList[i];
    accelValues[i] = accelValuesList[i];
}

Info << "Read " << timeAccel.size() << " acceleration points" << endl;
Info << "Time range: " << timeAccel[0] << " to "
     << timeAccel[timeAccel.size()-1] << " s" << endl;

if (timeAccel.size() < 2)
{
    FatalErrorIn("readAccelerogram.H")
        << "Accelerogram file must contain at least 2 data points"
        << abort(FatalError);
}

scalar maxAccel = 0.0;
scalar minAccel = 1e10;
scalar sumAccel = 0.0;

forAll(accelValues, i)
{
    if (mag(accelValues[i]) > maxAccel)
    {
        maxAccel = mag(accelValues[i]);
    }
    if (accelValues[i] < minAccel)
    {
        minAccel = accelValues[i];
    }
    sumAccel += accelValues[i];
}

scalar meanAccel = sumAccel / accelValues.size();

Info << "Peak Ground Acceleration (PGA): " << maxAccel << " m/s²" << endl;
Info << "Minimum acceleration: " << minAccel << " m/s²" << endl;
Info << "Mean acceleration: " << meanAccel << " m/s²" << endl;

scalar currentAcceleration = 0.0;

// ************************************************************************* //
