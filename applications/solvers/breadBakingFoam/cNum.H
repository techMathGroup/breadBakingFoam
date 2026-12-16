 /*---------------------------------------------------------------------------*\
   =========                 |
   \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
    \\    /   O peration     |
     \\  /    A nd           | www.openfoam.com
      \\/     M anipulation  |
 -------------------------------------------------------------------------------
     Copyright (C) 2011-2016 OpenFOAM Foundation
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
 
 Global
     CourantNo
 
 Description
     Calculates and outputs the mean and maximum Courant Numbers.
 
 \*---------------------------------------------------------------------------*/
 
 scalar CoNumG = 1;
 scalar CoNumL = 1;
 scalar meanCoNum = 0.0;

 volScalarField rhoGReal = alphaG * rhoG;
 volScalarField rhoLReal = alphaD * rhoSScalar * moisture;
 
 if (physics->mesh().nInternalFaces())
 {
     scalarField sumPhiG
     (
         fvc::surfaceSum((mag(jCFlux)+mag(jGFlux)))().primitiveField() / rhoGReal.primitiveField() 
        //  fvc::surfaceSum((mag(jLSurf)))().primitiveField() / rhoLReal.primitiveField()
     );

    scalarField sumPhiL
     (
        //  fvc::surfaceSum((mag(jCFlux)+mag(jGFlux)))().primitiveField() / rhoGReal.primitiveField() + 
         fvc::surfaceSum((mag(jLSurf)))().primitiveField() / rhoLReal.primitiveField()
     );
 
    //  for (const phaseModel& phase : fluid.phases())
    //  {
    //      sumPhi = max
    //      (
    //          sumPhi,
    //          fvc::surfaceSum(mag(phase.phi()))().primitiveField()
    //      );
    //  }
 
     CoNumG = 0.5*gMax(sumPhiG/physics->mesh().V().field())*runTime.deltaTValue();
     CoNumL = 0.5*gMax(sumPhiL/physics->mesh().V().field())*runTime.deltaTValue();
 
     meanCoNum =
         0.5*(gSum(sumPhiG)/gSum(physics->mesh().V().field()))*runTime.deltaTValue();
 }
 


scalar currentDt = runTime.deltaTValue();
// Info<< "deltaT = " << runTime.deltaTValue() << endl; //

scalar maxCo = runTime.controlDict().lookupOrDefault<scalar>("maxCo", 1.0);
scalar CoNum = max(CoNumG, CoNumL);
if (CoNum > SMALL)
{
    scalar newDeltaT = 1;
    if (CoNum < maxCo)
    {
        newDeltaT = currentDt + 0.01 * (currentDt * maxCo / CoNum - currentDt);
        runTime.setDeltaT(newDeltaT);
    }
    else
    {
        newDeltaT = currentDt * maxCo / CoNum ;
        runTime.setDeltaT(newDeltaT);
    }

    
 Info<< "Courant max G " << CoNumG 
    << "Courant max L " << CoNumL 
     << " maxSet: " << maxCo 
     << " newDt: " << newDeltaT << endl;
}

 
 // ************************************************************************* //