volScalarField kCrust = dimensionedScalar("kCrust", dimless/dimTime, 42e3) * Foam::exp(- 64151 / (8.314 * T/dummyT));


// -- crust formation
fvScalarMatrix crustEq
(
    // -- accumulation
    fvm::ddt(alphaCrust)

    ==

    // -- evaporation source
    kCrust * (1-alphaCrust)
);

crustEq.relax();

crustEq.solve().initialResidual();

alphaCrust.correctBoundaryConditions();

alphaCrust.relax();

// ************************************************************************* //