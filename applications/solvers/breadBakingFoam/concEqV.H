// -- conservation of the water wapor
fvScalarMatrix omegaVEq
(
    // -- accumulation
    alphaG / univR / T * pG * fvm::ddt(Mg, J, omegaV)
    + fvm::Sp(J * Mg / univR * ((1 / T) * fvc::ddt(alphaG, pG) + alphaG * pG * (- Foam::pow(T, - 2)) * fvc::ddt(T)), omegaV)

    // alphaG / univR / T * pG  * fvm::ddt(Mg,  omegaV)
    // + fvm::Sp(Mg / univR * ((1 / T) * fvc::ddt(alphaG, pG) + alphaG * pG * (- Foam::pow(T, - 2)) * fvc::ddt(T)), omegaV)

    // J * fvm::ddt(rhoG, alphaG, omegaV)
    // + rhoG * alphaG * omegaV * fvc::ddt(J)

    == 

    // -- Darcy diffusion
    // - fvc::laplacian(J * Finv & jGTilda * omegaV, pG)
    // - fvm::snGrad(omegaV) * jGFlux
    // - fvm::Sp(fvc::div(jGFlux), omegaV)
    - fvm::div(jGFlux, omegaV)
    //  fvc::laplacian(rhoG * gasDarcyMobility * omegaV, pG)

    // -- diffusion
    - fvm::laplacian(J * Finv & jDVTilda, omegaV)

    // - fvc::laplacian(J * Finv & jDVTilda / Mg * omegaV, Mg)

    // -- correction on diffusion
    // + fvm::laplacian(J*omegaV*(Finv & (jDVTilda - jDATilda)), omegaV)   // self: exact, positive
    // + fvc::laplacian(J*omegaV*(Finv & (jDCTilda - jDATilda)), omegaC)   // cross: gradient part only
    // + fvc::laplacian(J * omegaV * (Finv & jDATilda), omegaAir)

    // + fvm::laplacian(J * omegaV * (Finv & (jDVTilda)), omegaV)   // self: exact, positive
    // + fvc::laplacian(J * omegaC * (Finv & (jDCTilda)), omegaC)   // self: exact, positive
    // + fvc::laplacian(J * omegaAir * (Finv & (jDATilda)), omegaAir)   // self: exact, positive

    // - fvc::div(jCFlux.oldTime())
    - fvm::div(jCFlux, omegaV)


        // - liquidOutFlux

    // + fvm::laplacian(J * omegaV * (Finv & jDVTilda), omegaV)
    // + fvc::laplacian(J * omegaV * (Finv & jDCTilda), omegaC)
    // + fvc::laplacian(J * omegaV * (Finv & jDATilda), omegaAir)    
    
    // -- evaporation
    + J * evRate

    - fvm::Sp(J * kMPC * availSurf * Mg / univR / Foam::pow(T / dummyT, 0.5) / dummyT * pG, omegaV)
    + J * kMPC * availSurf * Mg / univR / Foam::pow(T / dummyT, 0.5) / dummyT * pG * omegaV

    // - liquidOutFlux
);

omegaVEq.relax();
omegaVResidual = omegaVEq.solve().initialResidual();

omegaV.relax();

omegaV.correctBoundaryConditions();

// ************************************************************************* //