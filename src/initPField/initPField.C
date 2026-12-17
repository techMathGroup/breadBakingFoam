/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Version:  v2312
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

Application
    initPField

Description
    Overwrites the internal field of cell-centred pressure fields in the
    start time directory, so that they start in hydrostatic equilibrium with
    gravity, following

        p = rho*|g|*( sqrt(r0^2 - x0^2) - y0 ) + pAtm

    where, for every cell centre C,

        x0 = (C - centre) & lateralDir     (lateral coordinate)
        y0 = (C - centre) & upDir          (vertical coordinate)

    so that (sqrt(r0^2 - x0^2) - y0) is the height of the free surface of a
    circle of radius r0 (axis = out of plane) above the cell.

    upDir defaults to -g/|g|, i.e. the direction opposite to gravity, so the
    law is independent of how the mesh happens to be oriented. lateralDir
    defaults to the horizontal axis with the largest mesh extent.

    With 'surfaceType plane' the circle is replaced by the horizontal plane
    through 'centre', giving the usual p = pAtm + rho*|g|*(depth).

    Boundary values are made consistent with the new internal field (treated
    like zeroGradient), exactly as setFields does; the boundary conditions
    themselves are not evaluated, so no solver-specific data is needed.

    Read the file system/initPFieldDict for the available entries. The
    boundary conditions and the field header are preserved; only the
    internalField (and the boundary values) are replaced.

Usage
    initPField [OPTIONS]
      -case <dir>   : case directory
      -region <name>: alternative region
      -dict <file>  : alternative initPFieldDict

See also
    setFields

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "uniformDimensionedFields.H"
#include "coupledFvPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Initialise the internal field of pressure-like volScalarFields with a\n"
        "hydrostatic law:\n"
        "    p = rho*|g|*(sqrt(r0^2 - x0^2) - y0) + pAtm\n"
        "with x0/y0 the lateral/vertical cell-centre coordinates measured from\n"
        "'centre' along lateralDir/upDir (upDir defaults to -g/|g|)."
    );

    #include "addRegionOption.H"
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createNamedMesh.H"

    const word dictName("initPFieldDict");

    #include "setSystemMeshDictionaryIO.H"

    IOdictionary dict(dictIO);

    const wordList fieldNames(dict.lookup("fields"));

    // -- Physics
    const scalar rho(readScalar(dict.lookup("rho")));
    const scalar pAtm(readScalar(dict.lookup("pAtm")));

    // Gravity: taken from the dictionary if given, else from constant/g
    vector g(vector::zero);
    if (dict.found("g"))
    {
        g = vector(dict.lookup("g"));
    }
    else
    {
        const uniformDimensionedVectorField gField
        (
            IOobject
            (
                "g",
                runTime.constant(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            )
        );
        g = gField.value();
    }

    const scalar gMag = mag(g);
    if (gMag < VSMALL)
    {
        FatalErrorInFunction
            << ": |g| = 0, so the hydrostatic law is meaningless." << nl
            << "    Set 'g' in " << dict.name()
            << " (or provide constant/g)" << exit(FatalError);
    }

    // -- Geometry of the free surface
    const word surfaceType(dict.lookup("surfaceType"));

    if (surfaceType != "circle" && surfaceType != "plane")
    {
        FatalErrorInFunction
            << ": unsupported surfaceType " << surfaceType << nl
            << "    Supported: circle | plane" << exit(FatalError);
    }

    scalar r0 = 0;
    if (surfaceType == "circle")
    {
        r0 = readScalar(dict.lookup("r0"));
        if (r0 <= 0)
        {
            FatalErrorInFunction
                << ": r0 must be > 0 for surfaceType circle" << exit(FatalError);
        }
    }

    const point centre(dict.lookup("centre"));

    // Up direction: opposite to gravity, unless given explicitly
    vector upDir(vector::zero);
    if (dict.found("upDir"))
    {
        upDir = vector(dict.lookup("upDir"));
    }
    else
    {
        upDir = -g/gMag;
    }
    if (mag(upDir) < VSMALL)
    {
        FatalErrorInFunction << ": upDir must not be zero" << exit(FatalError);
    }
    upDir.normalise();

    // Lateral direction: the horizontal axis with the largest extent,
    // unless given explicitly
    vector lateralDir(vector::zero);
    if (dict.found("lateralDir"))
    {
        lateralDir = vector(dict.lookup("lateralDir"));
        if (mag(lateralDir) < VSMALL)
        {
            FatalErrorInFunction
                << ": lateralDir must not be zero" << exit(FatalError);
        }
    }
    else
    {
        const vector extent = mesh.bounds().max() - mesh.bounds().min();

        scalar bestExtent = -1;
        for (direction cmpt=0; cmpt<3; ++cmpt)
        {
            vector axis(vector::zero);
            axis[cmpt] = 1;

            // Keep only the part normal to upDir
            axis -= (axis & upDir)*upDir;

            const scalar m = mag(axis);
            if (m > VSMALL)
            {
                axis /= m;
                const scalar e = mag(extent & axis);
                if (e > bestExtent)
                {
                    bestExtent = e;
                    lateralDir = axis;
                }
            }
        }

        if (mag(lateralDir) < VSMALL)
        {
            FatalErrorInFunction
                << ": could not determine a lateral direction from the mesh."
                << nl << "    Set 'lateralDir' in " << dict.name()
                << exit(FatalError);
        }
    }
    lateralDir.normalise();

    // Cells above the surface would get p < pAtm; by default they are
    // level with the surface instead
    const bool clampBelow = dict.lookupOrDefault("clampBelowSurface", true);

    Info<< "Initialising the internal field with" << nl
        << "    p = rho*|g|*(sqrt(r0^2 - x0^2) - y0) + pAtm" << nl
        << "    rho           = " << rho << nl
        << "    pAtm          = " << pAtm << nl
        << "    g             = " << g << "  (|g| = " << gMag << ")" << nl
        << "    surfaceType   = " << surfaceType << nl;
    if (surfaceType == "circle")
    {
        Info<< "    r0            = " << r0 << nl;
    }
    Info<< "    centre        = " << centre << nl
        << "    upDir         = " << upDir << nl
        << "    lateralDir    = " << lateralDir << nl
        << "    clampBelowSurface = " << clampBelow << nl
        << "    fields        = " << fieldNames << nl
        << "    time          = " << runTime.timeName() << nl << endl;

    // -- The law itself
    const vectorField C(mesh.C());

    scalarField values(C.size());

    scalar maxDepth = 0;
    label nAbove = 0;
    forAll(C, ci)
    {
        const vector rc = C[ci] - centre;

        // Coordinates measured from the centre of the circle
        const scalar y0 = rc & upDir;        // vertical
        const scalar x0 = rc & lateralDir;   // lateral

        // Height of the free surface above the cell
        scalar h = 0;
        if (surfaceType == "circle")
        {
            // Clamped so that |x0| > r0 cannot produce sqrt(< 0) = NaN
            scalar rootArg = sqr(r0) - sqr(x0);
            if (rootArg < 0)
            {
                rootArg = 0;
            }
            h = Foam::sqrt(rootArg) - y0;
        }
        else
        {
            h = -y0;
        }

        if (clampBelow && h < 0)
        {
            ++nAbove;
            h = 0;
        }

        maxDepth = max(maxDepth, h);
        values[ci] = rho*gMag*h + pAtm;
    }

    const scalar dp = rho*gMag*maxDepth;

    // -- Write the fields
    for (const word& fieldName : fieldNames)
    {
        // Check the field exists before reading it, to get a clean message
        IOobject fieldHeader
        (
            fieldName,
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ
        );

        if (!fieldHeader.typeHeaderOk<volScalarField>(true))
        {
            Warning<< "Field " << fieldName
                << " not found in " << runTime.timeName() << " - skipped"
                << endl;
            continue;
        }

        volScalarField field(fieldHeader, mesh, false);

        field.primitiveFieldRef() = values;

        // Make boundary values consistent - treat like zeroGradient, as
        // setFields does. Note that the boundary conditions are not
        // evaluated, so they may not need any solver-specific data.
        for (auto& pfld : field.boundaryFieldRef())
        {
            pfld = pfld.patchInternalField();
        }

        // Handle e.g. halo swaps
        field.boundaryFieldRef().evaluateCoupled<coupledFvPatch>();

        if (!field.write())
        {
            FatalErrorInFunction
                << ": failed writing field " << fieldName
                << exit(FatalError);
        }

        Info<< "    wrote " << fieldName
            << ": min = " << returnReduce(min(values), minOp<scalar>())
            << ", max = " << returnReduce(max(values), maxOp<scalar>())
            << "  (hydrostatic range = " << dp << " Pa)" << nl;
    }

    if (nAbove > 0)
    {
        Info<< nl << "    " << returnReduce(nAbove, sumOp<label>())
            << '/' << returnReduce(values.size(), sumOp<label>())
            << " cells lie above the free surface"
            << (clampBelow ? " and were set to pAtm" : "") << nl;
    }

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
