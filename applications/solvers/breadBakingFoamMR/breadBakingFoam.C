/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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
    breadBakingFoam

Group
    --

Description
    Transient solver for bread baking

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
// #include "fluidThermo.H"
// #include "turbulentFluidThermoModel.H"
#include "pimpleControl.H"
// #include "fvOptions.H"
#include "physicsModel.H"
// #include "interpolationTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver for bread baking"
    );

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"

    autoPtr<physicsModel> physics = physicsModel::New(runTime,"solid");

    Foam::autoPtr<Foam::fvMesh> mouldMeshPtr
    (
        new Foam::fvMesh
        (
            Foam::IOobject
            (
                "mould",
                runTime.timeName(),
                runTime,
                Foam::IOobject::MUST_READ
            )
        )
    );
    Foam::fvMesh& mouldMesh = mouldMeshPtr();

    volScalarField Tmould
    (
        IOobject
        (
            "T",
            runTime.timeName(),
            mouldMesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mouldMesh
    );

    #include "readTransportProperties.H"
    #include "createControlMy.H"
    #include "createFields.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        // -- turn off the printing of solver logs
        SolverPerformance<scalar>::debug = 0;
        SolverPerformance<vector>::debug = 0;

        physics().setDeltaT(runTime);

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        int iter = 0;   // -- counter of iterations of pimple loop
        pG.storePrevIter();
        Tmould.storePrevIter();

        while (pimple.loop())
        {
            #include "EMould.H"

            // -- evaporation source calculation 
            #include "compEvRate.H"

            // -- update of the effective diffusivity, heat conductivity and permeability
            #include "compEffProps.H"

            // -- fermentation source (kg/m3/s)
            #include "mCO2.H"

            // -- calculation of pre-coefficients for flux calculations
            jGTilda = - rhoG * gasDarcyMobility * Finv.T();
            jGTilda.correctBoundaryConditions();
            jDVTilda = - rhoG * DEffvM * Finv.T();
            jDVTilda.correctBoundaryConditions();
            jDCTilda = - rhoG * DEffcM * Finv.T();
            jDCTilda.correctBoundaryConditions();
            jDATilda = - rhoG * DEffaM * Finv.T();
            jDATilda.correctBoundaryConditions();

            // -- calculation of fluxes
            jGFlux = - fvc::interpolate(rhoG * gasDarcyMobility * J * Finv & (Finv.T() & fvc::grad(pG)), "permIntrp") & physics->mesh().Sf();
            jGSurf = jGFlux / mag(physics->mesh().Sf());
            jCO2Surf = (jGFlux + jCFlux) / mag(physics->mesh().Sf()) * fvc::interpolate(omegaC) - ((fvc::interpolate((rhoG * DEffcM * Finv.T() & fvc::grad(omegaC)), "DEffcInterp") & physics->mesh().Sf()) / mag(physics->mesh().Sf()));

            // -- explicit corection of diffusive flux
            // jC = - 0*(omegaV * (jDVTilda & fvc::grad(omegaV)) 
            //         + omegaC * (jDCTilda & fvc::grad(omegaC)) 
            //         + omegaAir * (jDATilda & fvc::grad(omegaAir)));

            jC = - ((jDVTilda & fvc::grad(omegaV)) 
                    + (jDCTilda & fvc::grad(omegaC)) 
                    + (jDATilda & fvc::grad(omegaAir)));
            jC.correctBoundaryConditions();
            jCFlux =  fvc::interpolate(jC) & physics->mesh().Sf();

                if (withDeformation == 1)
                {
                    for (int i = 0; i < nItersAfter; ++i)
                    {                    
                        // -- deformation laws --> solids4foam with custom visco-elastic model
                        physics->evolve();
                        
                        // -- deformation gradient
                        F = physics->mesh().lookupObject<volTensorField>("F");
                        F.correctBoundaryConditions();

                        // -- deformation gradient inverse
                        Finv = physics->mesh().lookupObject<volTensorField>("Finv");
                        Finv.correctBoundaryConditions();

                        // -- Jacobian of the deformation gradient
                        J = physics->mesh().lookupObject<volScalarField>("J");
                        J.correctBoundaryConditions();

                        alphaD = alphaD0 / J;
                        alphaD.correctBoundaryConditions();

                        alphaG = 1.0 - alphaD;
                        alphaG.correctBoundaryConditions();
                        
                    }
                }

            // -- overall gas-phase balance
            #include "concEqG.H"

            // -- species conservation
            #include "concEqC.H"
            #include "concEqV.H"

            // -- final specie
            omegaAir = 1.0 - omegaV - omegaC;    
            omegaAir.correctBoundaryConditions();

            // // -- overall mass conservation
            // #include "concEqG.H"

            // -- liquid water conservation
            #include "phiLEq.H"

            // -- dissolved CO2 conservation
            #include "disCO2Eqn.H"

            // -- enthalpy balance
            #include "EEqn.H"

            // -- color browning Eqn
            #include "crustEq.H"

            // -- gas properties calculation
            Mg = 1.0 / (omegaV / molMV + omegaC / molMC + omegaAir / molMAir);
            Mg.correctBoundaryConditions();

            // -- gas density calculation
            rhoG = Mg / univR / T * pG;
            // rhoG = molMC / univR / T * pG;
            rhoG.correctBoundaryConditions();

            // -- deformation update
            // if (pimple.finalIter())
            // {

            // }
            
            // -- additional calculations
            porosity = alphaG + (alphaD0 * rhoSScalar * moisture) / (rhoL);
            porosity.correctBoundaryConditions();
                        
            yV = omegaV / molMV * Mg;
            yV.correctBoundaryConditions();
            yC = omegaC / molMC * Mg;
            yC.correctBoundaryConditions();
            yA = omegaAir / molMAir * Mg;
            yA.correctBoundaryConditions();

            // -- basic log
            if (debug >= 1)
            {
                
                Info << "phiL   : res: " << phiLResidual << " Min (moisture): " << min(moisture).value() << ", max (moisture): " << max(moisture).value() << "." << endl;
                Info << "pG     : res: " << pResidual    << " Min (pG): " << min(pG).value() << ", max (pG): " << max(pG).value() << "." << endl;
                Info << "T      : res: " << TResidual    << " Min (T): " << min(T).value() << ", max (T): " << max(T).value() << "." << endl;
                Info << "omV    : res: " << omegaVResidual << " Min (omegaV): " << min(omegaV).value() << ", max (omegaV): " << max(omegaV).value() << "." << endl;
                Info << "omC    : res: " << omegaCResidual << " Min (omegaC): " << min(omegaC).value() << ", max (omegaC): " << max(omegaC).value() << "." << endl;
                Info << "Min (alphaG): " << min(alphaG).value() << ", max (alphaG): " << max(alphaG).value() << "." << endl;
                Info << "Min (J): " << min(J).value() << ", max (J): " << max(J).value() << "." << endl;
                Info << "Min (gasDarcyMobility): " << min(gasDarcyMobility).value() << ", max (gasDarcyMobility): " << max(gasDarcyMobility) << "." << endl;
                Info << "Min (jGFlux): " << min(jGFlux).value() << ", max (jGFlux): " << max(jGFlux) << "." << endl;
                Info << "Min (jCFlux): " << min(jCFlux).value() << ", max (jCFlux): " << max(jCFlux) << "." << endl;
                Info << "Min (jLSurf): " << min(jLSurf).value() << ", max (jLSurf): " << max(jLSurf) << "." << endl;
                Info << endl;
            }
            iter++;
        }

        physics().updateFields();

        physics().updateTotalFields();

        // -- Courant number update
        // #include "cNum.H"

        runTime.printExecutionTime(Info);
        
        runTime.write();
    
    }
    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
