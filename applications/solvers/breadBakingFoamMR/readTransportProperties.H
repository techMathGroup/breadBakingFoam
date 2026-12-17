Info<< "Reading transport and thermophysical properties\n" << endl; 

// -- transportProperties dictionary
IOdictionary transportProperties
(
    IOobject
    (
	"transportProperties",    // dictionary name
	runTime.constant(),     // dict is found in "constant"
	physics->mesh(),                   // registry for the dict
	IOobject::MUST_READ,    // must exist, otherwise failure
	IOobject::NO_WRITE      // dict is only read by the solver
    )
);

// -- thermophysicalProperties dictionary
IOdictionary thermophysicalProperties
(
    IOobject
    (
	"thermophysicalProperties",    // dictionary name
	runTime.constant(),     // dict is found in "constant"
	physics->mesh(),                   // registry for the dict
	IOobject::MUST_READ,    // must exist, otherwise failure
	IOobject::NO_WRITE      // dict is only read by the solver
    )
);

// -- reactiveProperties dictionary
IOdictionary reactiveProperties
(
    IOobject
    (
        "reactiveProperties",      // dictionary name
        runTime.constant(),            // dict is found in "constant"
        physics->mesh(),                      // registry for the dict
        IOobject::MUST_READ,        // must exist, otherwise failure
        IOobject::NO_WRITE          // dict is only read by the solver
    )
);

// -- fvSolution dictionary
IOdictionary fvSolution
(
    IOobject
    (
        "fvSolution",      // dictionary name
        runTime.system(),            // dict is found in "constant"
        physics->mesh(),                      // registry for the dict
        IOobject::MUST_READ,        // must exist, otherwise failure
        IOobject::NO_WRITE          // dict is only read by the solver
    )
);


// -- model transport parameters 
dimensionedScalar univR, gasPermeabilityRaw, gasPermeabilityBaked, kappaS;
scalar withDeformation, tortOpen, tortClosed, alphaD0, zhang, deltaSc, moistureMin, nItersAfter, TOpenG;
transportProperties.subDict("genProps").readEntry("univR", univR); // -- universal gas constant
transportProperties.readEntry("withDeformation", withDeformation);
transportProperties.readEntry("gasPermeabilityRaw", gasPermeabilityRaw);
transportProperties.readEntry("gasPermeabilityBaked", gasPermeabilityBaked);
transportProperties.readEntry("tortOpen", tortOpen);
transportProperties.readEntry("tortClosed", tortClosed);
transportProperties.readEntry("alphaD0",alphaD0);
transportProperties.readEntry("zhang",zhang);
transportProperties.readEntry("TOpenG",TOpenG);
transportProperties.readEntry("delta",deltaSc);
transportProperties.readEntry("moistureMin",moistureMin);
fvSolution.subDict("PIMPLE").readEntry("nItersAfter",nItersAfter);

// -- model thermophysical parameters 
dimensionedScalar rhoSScalar, rhoL, CpS, CpL, CpVapor, CpCO2, molMC, molMV, lambdaS, lambdaL, DG, Dl;
thermophysicalProperties.subDict("solid").readEntry("rho", rhoSScalar);
thermophysicalProperties.subDict("liquid").readEntry("rho", rhoL);
thermophysicalProperties.subDict("solid").readEntry("Cp", CpS);
thermophysicalProperties.subDict("liquid").readEntry("Cp", CpL);
thermophysicalProperties.subDict("vapor").readEntry("Cp", CpVapor);
thermophysicalProperties.subDict("CO2").readEntry("Cp", CpCO2);
thermophysicalProperties.subDict("solid").readEntry("lambda", lambdaS);
thermophysicalProperties.subDict("liquid").readEntry("lambda", lambdaL);
thermophysicalProperties.subDict("vapor").readEntry("molM", molMV);
thermophysicalProperties.subDict("CO2").readEntry("molM", molMC);
thermophysicalProperties.subDict("mixture").subDict("transport").readEntry("D", DG);
thermophysicalProperties.subDict("mixture").subDict("transport").readEntry("Dl", Dl);

dimensionedScalar molMAir (dimensionedScalar("molMAir", dimMass/dimMoles, 0.02897));
// dimensionedScalar molMAir (dimensionedScalar("molMAir", dimMass/dimMoles, 0.018));
dimensionedScalar CpAir = dimensionedScalar("CpAir", dimEnergy/dimMass/dimTemperature, 1005);


// omegaVInfInfDict_ = transportProperties.subDict("omegaVInfDict");
// Foam::interpolationTable<scalar> omegaVInfTable_ = Foam::interpolationTable<scalar>(transportProperties.subDict("omegaVInfTableDict"));


// -- reaction
dimensionedScalar dH, R0, kMPCOpen, kMPCClosed, TOpen, deltaTOpen, Tm, deltaT, evCoef1, evCoef2;
scalar nCoef;
reactiveProperties.subDict("reactProps").subDict("evaporation").readEntry("dH", dH);
reactiveProperties.subDict("reactProps").subDict("evaporation").readEntry("TOpen", TOpen);
reactiveProperties.subDict("reactProps").subDict("evaporation").readEntry("deltaTOpen", deltaTOpen);
reactiveProperties.subDict("reactProps").subDict("evaporation").readEntry("kMPCOpen", kMPCOpen);
reactiveProperties.subDict("reactProps").subDict("evaporation").readEntry("kMPCClosed", kMPCClosed);
reactiveProperties.subDict("reactProps").subDict("evaporation").readEntry("evCoef1", evCoef1);
reactiveProperties.subDict("reactProps").subDict("evaporation").readEntry("evCoef2", evCoef2);
reactiveProperties.subDict("reactProps").subDict("evaporation").readEntry("nCoef", nCoef);
reactiveProperties.subDict("reactProps").subDict("fermentation").readEntry("Tm", Tm);
reactiveProperties.subDict("reactProps").subDict("fermentation").readEntry("R0", R0);
reactiveProperties.subDict("reactProps").subDict("fermentation").readEntry("deltaT", deltaT);

dimensionedScalar dHConst("dummyDH", dH.dimensions(), 2257362.5);
dimensionedScalar TRef("TRef", dimTemperature, 300);

scalar invNCoeff = 1.0 / nCoef;

// -- dummies
dimensionedScalar dummyT (dimensionedScalar("dummyT", dimTemperature, 1));
dimensionedScalar dummyP (dimensionedScalar("dummyp", dimPressure, 1));
dimensionedScalar dummyCp (dimensionedScalar("dummyp", CpS.dimensions(), 1));
dimensionedScalar dummyLamdba (dimensionedScalar("dummyLamdba", lambdaS.dimensions(), 1));
dimensionedScalar dummyRho (dimensionedScalar("dummyRho", rhoSScalar.dimensions(), 1));
dimensionedScalar dummyD (dimensionedScalar("dummyD", DG.dimensions(), 1));
dimensionedScalar gasDynamicViscosityPrefactor
(
    "gasDynamicViscosityPrefactor",
    dimMass/dimLength/dimTime,
    1.52451e-6
);

double pResidual = 1;
double omegaVResidual = 1;
double omegaCResidual = 1;
double phiLResidual = 1;
double TResidual = 1;
int pNIter = 1;

// ************************************************************************* //
