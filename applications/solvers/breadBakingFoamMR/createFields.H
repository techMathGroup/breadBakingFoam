// -- debug level -- 3 debug levels, see ifs below
int debug = 1;
pimple.dict().readIfPresent("debug", debug);

// -- writing of fields according to debug level
Info << "Debug level: " << debug <<endl;

IOobject::writeOption writeOption1 = IOobject::NO_WRITE;
IOobject::writeOption writeOption2 = IOobject::NO_WRITE;
if (debug > 0)
{
    writeOption1 = IOobject::AUTO_WRITE;
}
if (debug == 2)
{
    writeOption2 = IOobject::AUTO_WRITE;
}

#include "createFieldsFromMesh.H"

#include "createEffProp.H"

volScalarField omegaAir
(
    IOobject
    (
        "omegaAir",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    1 - omegaV - omegaC,
    "calculated"
);
omegaAir.correctBoundaryConditions();

// forAll(omegaAir.boundaryField(), patchI)
// {
//     scalarField& omegaAirP = omegaAir.boundaryFieldRef()[patchI];
//     scalarField& omegaCP = omegaC.boundaryFieldRef()[patchI];
//     scalarField& omegaVP = omegaV.boundaryFieldRef()[patchI];

//     forAll(omegaAirP, faceI)
//     {
//         omegaAirP[faceI] = 1 - omegaVP[faceI] - omegaCP[faceI];
//     }
// }

// -- gas molar mass
volScalarField Mg 
(
    IOobject
    (
        "Mg",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    1.0 / (omegaV / molMV + omegaC / molMC + omegaAir / molMAir),
    // molMC * T / T,
    "calculated"
);
Mg.correctBoundaryConditions();

// Info << "molMV: " << molMV << ", molMC: " << molMC << ", molMAir: " << molMAir << endl;


// -- generation CO2 rate
volScalarField mCO2
(
    IOobject
    (
        "mCO2",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    R0*Foam::exp(-Foam::pow((T - Tm) / deltaT, 2)),
    "calculated"
);
mCO2.correctBoundaryConditions();

volTensorField F = physics->mesh().lookupObject<volTensorField>("F");

volTensorField Finv = physics->mesh().lookupObject<volTensorField>("Finv");

// -- Jacobian
volScalarField J = physics->mesh().lookupObject<volScalarField>("J");

// -- density of the gas in pores
volScalarField rhoG
(
    IOobject
    (
        "rhoG",
        runTime.timeName(),
        physics->mesh(),
        IOobject::NO_READ,
        writeOption1
    ),
    pG * Mg / univR / T,
    // pG * molMC / univR / T,
    "calculated"
);
rhoG.correctBoundaryConditions();

// -- density of the gas in pores
volScalarField yV
(
    IOobject
    (
        "yV",
        runTime.timeName(),
        physics->mesh(),
        IOobject::NO_READ,
        writeOption2
    ),
    omegaV / molMV * Mg,
    "calculated"
);
yV.correctBoundaryConditions();

volScalarField yC
(
    IOobject
    (
        "yC",
        runTime.timeName(),
        physics->mesh(),
        IOobject::NO_READ,
        writeOption2
    ),
    omegaC / molMC * Mg,
    "calculated"
);
yC.correctBoundaryConditions();

volScalarField yA
(
    IOobject
    (
        "yA",
        runTime.timeName(),
        physics->mesh(),
        IOobject::NO_READ,
        writeOption2
    ),
    omegaAir / molMAir * Mg,
    "calculated"
);
yA.correctBoundaryConditions();

// -- saturated pressure
volScalarField pSat
(
    IOobject
    (
        "pSat",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    dummyP * 1e3 * Foam::exp(16.2886 - 3816.44 / (T / dummyT - 46.13)),
    "calculated"
);
pSat.correctBoundaryConditions();

Info << "1" <<endl;

// -- water vapor mass fraction
// volScalarField omegaL
// (
//     IOobject
//     (
//         "omegaL",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         writeOption2
//     ),
//     1 - omegaS,
//     "calculated"
// );
// omegaL.correctBoundaryConditions();

// -- moisture content kgLwater/kGS
// volScalarField moisture
// (
//     IOobject
//     (
//         "moisture",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     omegaL / omegaS,
//     "calculated"
// );
// moisture.correctBoundaryConditions();

// -- evaporation rate
volScalarField evRate
(
    IOobject
    (
        "evRate",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    kMPCOpen * molMC / univR / T * (pG) * 0,
    "calculated"
);
evRate.correctBoundaryConditions();

// -- permeability
// -- legacy from Zhang
// volScalarField kGForPerm
// (
//     IOobject
//     (
//         "kGForPerm",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         writeOption2
//     ),
//     (1 - 1.1 * (alphaL / (1 - alphaS))),
//     "zeroGradient"
// );

volScalarField nuG
(
    IOobject
    (
        "nuG",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    gasDynamicViscosityPrefactor * Foam::pow(T / dummyT, 1.5) / (T / dummyT + 232.113),
    "calculated"
);
nuG.correctBoundaryConditions();

// -- gas Darcy mobility: intrinsic permeability / dynamic viscosity
volScalarField gasDarcyMobility
(
    IOobject
    (
        "gasDarcyMobility",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    gasPermeabilityRaw / nuG,
    "calculated"
);
gasDarcyMobility.correctBoundaryConditions();

// -- pores opening function
volScalarField alpha
(
    IOobject
    (
        "alpha",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    Foam::atan((T / dummyT - TOpen - 273.15) / (deltaTOpen * 0.125)) / 3.1415 + 0.5,
    // "calculated"
    "zeroGradient"
);
alpha.correctBoundaryConditions();

// -- Darcy gas flux
volTensorField jGTilda
(
    IOobject
    (
        "jGTilda",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    - rhoG * gasDarcyMobility * Finv.T(),
    "calculated"
);
jGTilda.correctBoundaryConditions();

// -- water vapor diffusive flux
volTensorField jDVTilda
(
    IOobject
    (
        "jDVTilda",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    - rhoG * DEffvM * Finv.T(),
    "calculated"
);
jDVTilda.correctBoundaryConditions();

volTensorField jDCTilda
(
    IOobject
    (
        "jDCTilda",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    - rhoG * DEffcM * Finv.T(),
    "calculated"
);
jDCTilda.correctBoundaryConditions();


volTensorField jDATilda
(
    IOobject
    (
        "jDATilda",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    - rhoG * DEffaM * Finv.T(),
    "calculated"
);
jDATilda.correctBoundaryConditions();

Info << "2" <<endl;

volVectorField jC
(
    IOobject
    (
        "jC",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    // physics->mesh(),
    - 3*(omegaV * (jDVTilda & fvc::grad(omegaV)) + omegaC * (jDCTilda & fvc::grad(omegaC)) + omegaAir * (jDATilda & fvc::grad(omegaAir))),
    "calculated"
);
jC.correctBoundaryConditions();

surfaceScalarField jCFlux
(
    IOobject
    (
        "jCFlux",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    // physics->mesh(),
    // - 3*(fvc::interpolate(omegaV) * (fvc::interpolate(jDVTilda) & fvc::snGrad(omegaV)) + fvc::interpolate(omegaC) * (fvc::interpolate(jDCTilda) & fvc::snGrad(omegaC)) + fvc::interpolate(omegaAir) * (fvc::interpolate(jDATilda) & fvc::snGrad(omegaAir)))
    //  3*(fvc::interpolate(omegaV * rhoG * DEffaM) * ( fvc::snGrad(omegaV)) + fvc::interpolate(omegaC * rhoG * DEffaM) * ( fvc::snGrad(omegaC)) + fvc::interpolate(omegaAir * rhoG * DEffaM) * (fvc::snGrad(omegaAir)))
    0*linearInterpolate(jC) & physics->mesh().Sf()
);
// jC.correctBoundaryConditions();


// volVectorField fluxG
// (
//     IOobject
//     (
//         "fluxG",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         writeOption2
//     ),
//     - rhoG * gasDarcyMobility * fvc::grad(pG)
// );

volScalarField alphaD
(
    IOobject
    (
        "alphaD",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    alphaD0 / J,
    "calculated"
);
alphaD.correctBoundaryConditions();

volScalarField alphaG
(
    IOobject
    (
        "alphaG",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    1 - alphaD,
    "calculated"
);
alphaG.correctBoundaryConditions();
Info << "3" <<endl;


// volScalarField preCoef = - alphaG * rhoG * gasDarcyMobility;

// surfaceScalarField CO2Flux
// (
//     IOobject
//     (
//         "CO2Flux",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         writeOption1
//     ),
//     ((fvc::interpolate(preCoef * J) / mag(physics->mesh().Sf()))) * (fvc::interpolate(fvc::grad(pG)) & (fvc::interpolate(Finv.T()) & physics->mesh().Sf()))
// );


// volScalarField rhoS
// (
//     IOobject
//     (
//         "rhoS",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         writeOption2
//     ),
//     physics->mesh(),
//     rhoSScalar,
// );


// volScalarField artP
// (
//     IOobject
//     (
//         "artP",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     1e3 * rhoS / rhoSScalar * dummyP
// );

// volScalarField yield
// (
//     IOobject
//     (
//         "yield",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     physics->mesh(),
//     dimensionedScalar("yield", dimless, 0)
// );

volScalarField awPSat
(
    IOobject
    (
        "awPSat",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    aw * pSat,
    "calculated"
);
awPSat.correctBoundaryConditions();

volScalarField availSurf
(
    IOobject
    (
        "availSurf",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    physics->mesh(),
    dimensionedScalar("availSurf", dimless, 1),
    "calculated"
);
availSurf.correctBoundaryConditions();

Info << "4" <<endl;


// volVectorField jDiffNow
// (
//     IOobject
//     (
//         "jDiffNow",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     - J * (Finv & (omegaV * ((jGTilda & fvc::grad(pG)) + (jDVTilda & fvc::grad(Mg) / Mg)) + (jDVTilda & fvc::grad(omegaV))))
// );



volScalarField pV
(
    IOobject
    (
        "pV",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    pG * yV,
    "calculated"
);
pV.correctBoundaryConditions();

volScalarField delta
(
    IOobject
    (
        "delta",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    1 - Foam::pow((alphaG), 1.0/3.0),
    "calculated"
);
delta = delta * 0 + deltaSc;
delta.correctBoundaryConditions();

volVectorField jVE
(
    IOobject
    (
        "jVE",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    omegaV * (jGTilda & fvc::grad(pG)) + (jDVTilda & fvc::grad(omegaV)) + jC,
    "calculated"
);
jVE.correctBoundaryConditions();

volVectorField jCE
(
    IOobject
    (
        "jCE",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    omegaC * (jGTilda & fvc::grad(pG)) + (jDCTilda & fvc::grad(omegaC)) + jC,
    "calculated"
);
jCE.correctBoundaryConditions();

volVectorField jAE
(
    IOobject
    (
        "jAE",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    omegaAir * (jGTilda & fvc::grad(pG)) + (jDATilda & fvc::grad(omegaAir)) + jC,
    "calculated"
);
jAE.correctBoundaryConditions();

// surfaceScalarField sumJiHi
// (
//     IOobject
//     (
//         "sumJiHi",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         IOobject::NO_WRITE
//     ),
//     0 * (fvc::interpolate((jVE * (CpVapor * (T - TRef)))) & physics->mesh().Sf() / mag(physics->mesh().Sf())),
//     "calculated"
// );
// sumJiHi.correctBoundaryConditions();


// surfaceScalarField jCO2Sf
// (
//     IOobject
//     (
//         "jCO2Sf",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         writeOption2
//     ),
//     // physics->mesh(),
//     physics->mesh().Sf() & fvc::interpolate(jCE)
// );
// jCO2Sf.correctBoundaryConditions();

Info << "5" <<endl;


volScalarField dPSatAwdT
(
    IOobject
    (
        "dPSatAwdT",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    3.81644e6*Foam::exp((81.443*T/dummyT - 22839.16559)/(5.*T/dummyT - 230.65))/(Foam::pow(T/dummyT - 46.13, 2)) * dummyP / dummyT * aw,
    "calculated"
);
dPSatAwdT.correctBoundaryConditions();

volScalarField dPSatAwWdX
(
    IOobject
    (
        "dPSatAwWdX",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    0.06230065326*Foam::exp(-0.07987263239/(Foam::pow(moisture, 0.78)))/(Foam::pow(moisture,1.78)) * pSat,
    "calculated"
);
dPSatAwWdX.correctBoundaryConditions();

volScalarField dKoeffLucas
(
    IOobject
    (
        "dKoeffLucas",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    (1 - alpha) * alphaG / ((1 - delta) * (univR * T / molMV * (1 - yV) / Dvc) + delta * (1.0 / (rhoL * Dl) * dPSatAwWdX + dHConst / lambdaS * dPSatAwdT) ),
    "calculated"
);
dKoeffLucas.correctBoundaryConditions();

volScalarField kMPC
(
    IOobject
    (
        "kMPC",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    alpha * kMPCOpen + (1 - alpha) * kMPCClosed,
    "calculated"
);
kMPC.correctBoundaryConditions();

Info << "6" <<endl;



volScalarField Sl
(
    IOobject
    (
        "Sl",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    alphaG*0,
    "calculated"
);
Sl.correctBoundaryConditions();

volScalarField mCO2Dis
(
    IOobject
    (
        "mCO2Dis",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    0.0 * Foam::exp(-0.00207 * (T / dummyT - 273)) * fvc::ddt(T) * 1e-3 * rhoSScalar * alphaD / dummyT,
    "calculated"
);
mCO2Dis.correctBoundaryConditions();

// volVectorField jL
// (
//     IOobject
//     (
//         "jL",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::READ_IF_PRESENT,
//         writeOption2
//     ),
    
// );
// jL.correctBoundaryConditions();

surfaceScalarField jLSurf
(
    IOobject
    (
        "jLSurf",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    - linearInterpolate(Finv & (dKoeffLucas * ((Finv.T() & fvc::grad(pV))))) & physics->mesh().Sf()
);



surfaceScalarField jGFlux
(
    IOobject
    (
        "jGFlux",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    - linearInterpolate(rhoG * gasDarcyMobility * J * Finv & (Finv.T() & fvc::grad(pG))) & physics->mesh().Sf()
);

surfaceScalarField jGSurf
(
    IOobject
    (
        "jGSurf",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    jGFlux / mag(physics->mesh().Sf())
);


surfaceScalarField jCO2Surf
(
    IOobject
    (
        "jCO2Surf",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    jGSurf * fvc::interpolate(omegaC) - ((fvc::interpolate((rhoG * DEffcM * Finv.T() & fvc::grad(omegaC)), "DEffcInterp") & physics->mesh().Sf()) / mag(physics->mesh().Sf()))
);

volScalarField pCSat
(
    IOobject
    (
        "pCSat",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    pSat,
    "calculated"
);

volScalarField porosity
(
    IOobject
    (
        "porosity",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption1
    ),
    alphaG + (alphaD0 * rhoSScalar * moisture) / (rhoL),
    "calculated"
);

// surfaceScalarField jLSurf = - linearInterpolate(Finv & (dKoeffLucas * ((Finv.T() & fvc::grad(pV))))) & physics->mesh().Sf();

volScalarField liquidOutFlux
(
    IOobject
    (
        "liquidOutFlux",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    fvc::div(jLSurf),
    "calculated"
);

dimensionedScalar KH0("KH0", dimensionSet(0, 0, 0, 0, 0, 0, 0), 0.035);
volScalarField kH = KH0 * Foam::exp(2400.0 * (1.0 / (T / dummyT) - 1.0 / 298.15));
// dimensionedScalar kCO2("kCO2", dimensionSet(0, -2, 1, 0, 0, 0, 0), 0.15);
// dimensionedScalar kCO2("kCO2", dimensionSet(0, -2, 1, 0, 0, 0, 0), 1);
// volScalarField kCO2VSF = kCO2 * availSurf / 8.314 / Foam::pow(T / dummyT, 0.5) * molMC.value();
volScalarField kCO2VSF = kMPCOpen * dimensionedScalar("kCO2", dimensionSet(0, -2, 2, 0, 0, 0, 0), 1) * availSurf / 8.314 / Foam::pow(T / dummyT, 0.5) * molMC.value();
mCO2Dis = kCO2VSF * (1e5 * XCO2InL / kH / molMC.value() * dummyP - yC * pG);
pCSat = 1e5 * XCO2InL / kH / molMC.value() * dummyP;


// surfaceScalarField jLCorrIntoLiquid = 0*jLCorr;



// -- basic info about initialization of the fields 
Info << "Min (pG): " << min(pG).value() << ", max (pG): " << max(pG).value() << "." << endl;
Info << "Min (pSat): " << min(pSat).value() << ", max (pSat): " << max(pSat).value() << "." << endl;
Info << "Min (rhoG): " << min(rhoG).value() << ", max (rhoG): " << max(rhoG).value() << "." << endl;
Info << "Min (T): " << min(T).value() << ", max (T): " << max(T).value() << "." << endl;
Info << "univR: " << univR.value() << endl;
Info << "Min (moisture): " << min(moisture).value() << ", max (moisture): " << max(moisture) << "." << endl;
Info << "Min (gasDarcyMobility): " << min(gasDarcyMobility).value() << ", max (gasDarcyMobility): " << max(gasDarcyMobility) << "." << endl;
Info << "Min (moistureMin): " << moistureMin << endl;

// ************************************************************************* //
