dimensionedScalar rhoMould("rhoMould", dimMass / dimVolume, 2225);
dimensionedScalar CpMould("CpMould", dimEnergy / dimMass / dimTemperature, 835);
dimensionedScalar lamMould("lamMould", dimEnergy / dimTime / dimLength / dimTemperature, 1.4);

// -- enthalpy conservation
{
    fvScalarMatrix EEqnMould
    (
        fvm::ddt(rhoMould * CpMould, Tmould)

        == 

        fvm::laplacian(lamMould, Tmould)
    );



    EEqnMould.relax();

    EEqnMould.solve().initialResidual();

    Tmould.relax();
    Tmould.correctBoundaryConditions();
}

// ************************************************************************* //

