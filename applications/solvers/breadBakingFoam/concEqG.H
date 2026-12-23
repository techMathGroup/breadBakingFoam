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

    // + fvm::div(fvc::interpolate(physics->U() * Mg / T) & physics->mesh().Sf() / univR, pG)

    // + J * mCO2Dis

    // + fvc::laplacian(3 * J * omegaV * (Finv & (jDVTilda)), omegaV)   // self: exact, positive
    // + fvc::laplacian(3 * J * omegaC * (Finv & (jDCTilda)), omegaC)   // self: exact, positive
    // + fvc::laplacian(3 * J * omegaAir * (Finv & (jDATilda)), omegaAir)   // self: exact, positive

    // + fvc::laplacian(J * (Finv & jDVTilda), omegaV)
    // + fvc::laplacian(J * (Finv & jDCTilda), omegaC)
    // + fvc::laplacian(J * (Finv & jDATilda), omegaAir)  

    // - fvc::laplacian(J * Finv & jDVTilda, omegaV)
    // - fvc::laplacian(J * Finv & jDCTilda, omegaC)
    // - fvc::laplacian(J * Finv & jDATilda, omegaAir)

    // + fvc::div(jCFlux.oldTime())
    // - fvc::div(jCFlux)

    // - fvc::div(jCFlux * 3)

    // + liquidOutFlux * (molMC / molMV - 1)
    // + fvc::laplacian(J * omegaC * (Finv & jDVTilda), omegaV)
    // + fvc::laplacian(J * omegaC * (Finv & jDCTilda), omegaC)
    // + fvc::laplacian(J * omegaC * (Finv & jDATilda), omegaAir)

    // - fvc::laplacian(J * Finv & jDVTilda * omegaV / Mg, Mg)
    // - fvc::laplacian(J * Finv & jDCTilda * omegaC / Mg, Mg)
    // - fvc::laplacian(J * Finv & jDATilda * omegaAir / Mg, Mg)

    // -- CO2 generation by fermentation 
    + J * mCO2

    // -- water evaporation
    + J * evRate

    // -- linearization of evaporation
    - fvm::Sp(J * kMPC * availSurf / univR / Foam::pow(T / dummyT, 0.5) / dummyT * yV * molMV, pG)
    + J * kMPC * availSurf / univR / Foam::pow(T / dummyT, 0.5) / dummyT * yV * molMV * pG

    // - liquidOutFlux
);

// jGFlux = fvc::interpolate(rhoG * gasDarcyMobility * J * Finv & (Finv.T() & fvc::grad(pG))) & physics->mesh().Sf();
// jGFlux = pGEq.flux();



pGEq.relax();

SolverPerformance<scalar>::debug = 1;

const solverPerformance& sp = pGEq.solve();
pResidual = sp.initialResidual();
pNIter = sp.nIterations();

SolverPerformance<scalar>::debug = 0;

pG.relax();

pG.correctBoundaryConditions();

// ************************************************************************* //