// -- surface liquid flux by Lucas
tmp<volVectorField> jL = -dKoeffLucas * ((Finv.T() & fvc::grad(awPSat)));
// tmp<volVectorField> jL = -dKoeffLucas * ((Finv.T() & fvc::grad(pV)));
jLSurf = fvc::interpolate(J * (Finv & jL)) & physics->mesh().Sf();

// -- disable flux through boundaries
forAll(jLSurf.boundaryField(), patchI)
{
    if (jLSurf.boundaryField()[patchI].type() == "calculated")
    {
        scalarField& jLSurfP = jLSurf.boundaryFieldRef()[patchI];
        forAll(jLSurfP, faceI)
        {
            jLSurfP[faceI] = 0;
        }
    }
}

surfaceScalarField omegaVSurf = fvc::interpolate(omegaV);
forAll(jLSurf, faceI)
{
    if (omegaVSurf[faceI] < SMALL)
    {
        jLSurf[faceI] = 0;
    }
}

liquidOutFlux = fvc::div(jLSurf);

// -- conservation of the liquid water
//
//    The evaporation source is now linearised w.r.t. moisture (a Newton step
//    about the current iterate moistureSafe):
//        -J*evRate(moisture) ~= -J*evRate - J*dEvRateDm*(moisture - moistureSafe)
//    The X-dependent part is treated implicitly on the LHS (coefficient > 0, so
//    it adds to the diagonal), and the add-back on the RHS keeps the source
//    itself unchanged. At the fixed point moisture == moistureSafe, so the two
//    new terms cancel exactly and the converged solution is unaltered.

// volScalarField DPhiL = dimensionedScalar("dummyD", dimLength * dimLength / dimTime, 1e-9) * Foam::exp((porosity) * (-2.8 + 2 * moisture));

fvScalarMatrix concEqL
(
    // -- accumulation
    alphaD0 * rhoSScalar * fvm::ddt(moisture)

    // -- implicit part of the evaporation source
    // + fvm::Sp(J * dEvRateDm, moisture)

    ==

    fvm::laplacian(rhoL * dimensionedScalar("dummyD", dimLength * dimLength / dimTime, 1e-9) * J * (Finv & Finv.T()), moisture)

    // -- evaporation source (explicit part, as before)
    - J * evRate

    // -- add-back of the linearised part
    // + J * dEvRateDm * moistureSafe

    // -- liquid flux (still explicit in moisture, via grad(awPSat) above)
    - liquidOutFlux
);

concEqL.relax();

phiLResidual = concEqL.solve().initialResidual();

moisture.correctBoundaryConditions();

moisture.relax();



// ************************************************************************* //