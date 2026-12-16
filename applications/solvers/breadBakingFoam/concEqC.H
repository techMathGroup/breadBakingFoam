// -- conservation of the CO2
fvScalarMatrix omegaCEq
(
    // -- accumulation
    alphaG / univR / T * pG * fvm::ddt(Mg, J, omegaC)
    + fvm::Sp(J * Mg / univR * ((1 / T) * fvc::ddt(alphaG, pG) + alphaG * pG * (- Foam::pow(T, - 2)) * fvc::ddt(T)), omegaC)

    // alphaG / univR / T * pG * fvm::ddt(Mg, omegaC)
    // + fvm::Sp(Mg / univR * ((1 / T) * fvc::ddt(alphaG, pG) + alphaG * pG * (- Foam::pow(T, - 2)) * fvc::ddt(T)), omegaC)

    // J * fvm::ddt(rhoG, alphaG, omegaC)
    // + rhoG * alphaG * omegaC * fvc::ddt(J)


    == 

    // -- Darcy diffusion
    // - fvc::laplacian(J * Finv & jGTilda * omegaC, pG)
    // - fvm::snGrad(omegaV) * jGFlux
    // - fvm::Sp(fvc::div(jGFlux), omegaV)
    - fvm::div(jGFlux, omegaC)

    //  fvc::laplacian(rhoG * gasDarcyMobility * omegaC, pG)

    // -- diffusion
    - fvm::laplacian(J * Finv & jDCTilda, omegaC)

    // - fvc::laplacian(J * Finv & jDCTilda / Mg * omegaC, Mg)

    // -- correction on mixture-averaged diffusion
    // + fvc::laplacian(J*omegaC*(Finv & (jDVTilda - jDATilda)), omegaV)   // self: exact, positive
    // + fvm::laplacian(J*omegaC*(Finv & (jDCTilda - jDATilda)), omegaC)   // cross: gradient part only

    // + fvc::laplacian(J * omegaV * (Finv & (jDVTilda)), omegaV)   // self: exact, positive
    // + fvm::laplacian(J * omegaC * (Finv & (jDCTilda)), omegaC)   // self: exact, positive
    // + fvc::laplacian(J * omegaAir * (Finv & (jDATilda)), omegaAir)   // self: exact, positive

    // + fvc::div(jCFlux.oldTime() / 3.0)
    - fvm::div(jCFlux, omegaC)

    // + liquidOutFlux * molMC / molMV


    // + fvc::laplacian(J * omegaC * (Finv & jDVTilda), omegaV)
    // + fvm::laplacian(J * omegaC * (Finv & jDCTilda), omegaC)
    // + fvc::laplacian(J * omegaC * (Finv & jDATilda), omegaAir)
    
    // -- CO2 generation by fermentation
    + J * mCO2

    // -- CO2 dissolution
    + J * (kCO2VSF * (1e5 / kH / molMC.value() * dummyP) * XCO2InL)
    - fvm::Sp(J * kCO2VSF * pG * Mg / molMC, omegaC)
    // + J * mCO2Dis
);

omegaCEq.relax();

omegaCResidual = mag(omegaCEq.solve().initialResidual());

omegaC.relax();

omegaC.correctBoundaryConditions();


// ************************************************************************* //