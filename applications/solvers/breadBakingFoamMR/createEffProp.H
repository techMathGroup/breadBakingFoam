// -- placeholder for effective heat conductivity
dimensionedScalar moistureFloor("moistureFloor", dimless, SMALL);

volScalarField moistureSafe
(
    IOobject
    (
        "moistureSafe",
        runTime.timeName(),
        physics->mesh(),
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    max(moisture, moistureFloor),
    "calculated"
);

// -- prefactor of the evaporation source, so that evRate = kEvap*(awPSat - pV)
//     [kg/m3/s/Pa]. Recomputed at the top of every inner iteration in
//     compEvRate.H, hence NO_READ: reading a stale value from a restart time
//     directory would silently corrupt the source linearisation below.
volScalarField kEvap
(
    IOobject
    (
        "kEvap",
        runTime.timeName(),
        physics->mesh(),
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    physics->mesh(),
    dimensionedScalar("kEvap0", dimMass/dimVolume/dimTime/dimPressure, 0),
    "calculated"
);

// -- derivative of the evaporation rate w.r.t. the moisture content,
//     dEvRateDm = kEvap*d(aw*pSat)/d(moisture) >= 0   [kg/m3/s]
// volScalarField dEvRateDm
// (
//     IOobject
//     (
//         "dEvRateDm",
//         runTime.timeName(),
//         physics->mesh(),
//         IOobject::NO_READ,
//         writeOption2
//     ),
//     physics->mesh(),
//     dimensionedScalar("dEvRateDm0", dimMass/dimVolume/dimTime, 0),
//     "calculated"
// );

volScalarField lambdaEff
(
    IOobject
    (
        "lambdaEff",
        runTime.timeName(),
        physics->mesh(),
        IOobject::NO_READ,
        IOobject::AUTO_WRITE,
    ),
    lambdaS * omegaV,
    "calculated"
);
lambdaEff.correctBoundaryConditions();

// -- placeholder for efective diffusion coefficient
volScalarField DEffvM
(
    IOobject
    (
        "DEffvM", 
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    DG * omegaV,
    "calculated"
);
DEffvM.correctBoundaryConditions();

volScalarField DEffcM 
(
    IOobject
    (
        "DEffcM", 
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    DG * omegaV,
    "calculated"
);
DEffcM.correctBoundaryConditions();

volScalarField DEffaM 
(
    IOobject
    (
        "DEffaM", 
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    DG * omegaV,
    "calculated"
);
DEffaM.correctBoundaryConditions();

volScalarField Dvc 
(
    IOobject
    (
        "Dvc", 
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    dimensionedScalar("Dvc", DG.dimensions(), 2.15e-5) * Foam::pow(T / dimensionedScalar("dummyT", dimTemperature, 300), 1.75),
    "calculated"
);
Dvc.correctBoundaryConditions();

volScalarField Dva 
(
    IOobject
    (
        "Dva", 
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    dimensionedScalar("Dva", DG.dimensions(), 2.65e-5) * Foam::pow(T / dimensionedScalar("dummyT", dimTemperature, 300), 1.75),
    "calculated"
);
Dva.correctBoundaryConditions();

volScalarField Dca 
(
    IOobject
    (
        "Dca", 
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    dimensionedScalar("Dca", DG.dimensions(), 1.67e-5) * Foam::pow(T / dimensionedScalar("dummyT", dimTemperature, 300), 1.75),
    "calculated"
);
Dca.correctBoundaryConditions();

volScalarField a
(
    IOobject
    (
        "a",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    physics->mesh(),
    // Foam::exp(evCoef1 * T / dummyT + evCoef2),
    dimensionedScalar("a", evCoef2.dimensions(), 1),
    "calculated"
);
a.correctBoundaryConditions();

volScalarField aw
(
    IOobject
    (
        "aw",
        runTime.timeName(),
        physics->mesh(),
        IOobject::READ_IF_PRESENT,
        writeOption2
    ),
    physics->mesh(),
    // Foam::exp(evCoef1 * T / dummyT + evCoef2),
    dimensionedScalar("aw", dimless, 0),
    "calculated"
);
aw.correctBoundaryConditions();



// ************************************************************************* //