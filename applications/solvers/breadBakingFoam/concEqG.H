// -- gas phase conservation
fvScalarMatrix pGEq
(
    // -- accumulation
    alphaG / univR / T * fvm::ddt(Mg, J, pG)
    + fvm::Sp(J * Mg / univR * ((1 / T) * fvc::ddt(alphaG) + alphaG * (- Foam::pow(T, - 2)) * fvc::ddt(T)), pG)

    // alphaG / univR / T * fvm::ddt(Mg, pG)
    // + fvm::Sp(Mg / univR * ((1 / T) * fvc::ddt(alphaG) + alphaG * (- Foam::pow(T, - 2)) * fvc::ddt(T)), pG)

    == 

    // -- Darcy diffusion
    - fvm::laplacian(J * Finv & jGTilda, pG)
    //  fvm::laplacian(rhoG * gasDarcyMobility, pG)

    // -- CO2 dissolution 
    + J * (kCO2VSF * (1e5 / kH / molMC.value() * dummyP) * XCO2InL)
    - fvm::Sp(J * kCO2VSF * yC, pG)

    // -- CO2 generation by fermentation 
    + J * mCO2

    // -- water evaporation
    + J * evRate

    // -- linearization of evaporation
    - fvm::Sp(J * kMPC * availSurf / univR / Foam::pow(T / dummyT, 0.5) / dummyT * yV * molMV, pG)
    + J * kMPC * availSurf / univR / Foam::pow(T / dummyT, 0.5) / dummyT * yV * molMV * pG

    // - liquidOutFlux
);

pGEq.relax();

SolverPerformance<scalar>::debug = 1;

const solverPerformance& sp = pGEq.solve();
pResidual = sp.initialResidual();
pNIter = sp.nIterations();

SolverPerformance<scalar>::debug = 0;

pG.relax();

pG.correctBoundaryConditions();

// ************************************************************************* //