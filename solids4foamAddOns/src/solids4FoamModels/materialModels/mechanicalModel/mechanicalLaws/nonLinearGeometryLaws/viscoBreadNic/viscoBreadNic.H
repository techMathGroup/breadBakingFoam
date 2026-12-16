/*---------------------------------------------------------------------------*\
License
    This file is part of solids4foam.

    solids4foam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    solids4foam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with solids4foam.  If not, see <http://www.gnu.org/licenses/>.

Class
    viscoBreadNic

Description
    Hyper-elasto-plastic mechanical law as described by Simo & Hughes (1998)
    in Box 9.1.

    Neo-Hookean elasticity with Mises/J2 plasticity.

    For elastic parameters, the user can specify:
        - Young's modulus (E) and Poisson's ratio (nu)
    or
        - Shear modulus (mu) and bulk modulus (K)

    More details found in:

    Simo & Hughes, Computational Inelasticity, 1998, Springer.

    P. Cardiff, Z. Tukovic, P. De Jaeger, M. Clancy and A. Ivankovic. A
    Lagrangian cell-centred finite volume method for metal forming simulation,
    doi=10.1002/nme.5345.

SourceFiles
    viscoBreadNic.C

Author
    Philip Cardiff, UCD. All rights reserved.

\*---------------------------------------------------------------------------*/

#ifndef viscoBreadNic_H
#define viscoBreadNic_H

#include "mechanicalLaw.H"
#include "interpolationTable.H"
#ifdef OPENFOAM_NOT_EXTEND
    #include "surfaceFields.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class linearElastic Declaration
\*---------------------------------------------------------------------------*/

class viscoBreadNic
:
    public mechanicalLaw
{
    // Private data

        //- Shear modulus
        dimensionedScalar mu_;

        //- Bulk modulus
        dimensionedScalar K_;

        //- Jacobian of the toal deformation gradient volField
        autoPtr<volScalarField> JPtr_;

        //- Jacobian of the toal deformation gradient surfaceField
        autoPtr<surfaceScalarField> JfPtr_;

        volScalarField T_;
        volScalarField alphaG_;
        volScalarField tau1VSF_;
        volScalarField tau2VSF_;
        volTensorField invF_;
        // surfaceTensorField invFf_;
        volSymmTensorField S_;
        // surfaceTensorField Sf_;
        // volTensorField dEpsPInit_;
        // volTensorField dSigmaTensP_;
        // surfaceTensorField dEpsPInitf_;
        // volTensorField dE_;
        // surfaceTensorField dEpsInitf_;
        // volSymmTensorField dSigma_;
        // surfaceSymmTensorField dSigmaf_;
        // volSymmTensorField dSigmaP_;
        volSymmTensorField SEl1_;
        volSymmTensorField SEl2_;
        volSymmTensorField SV1_;
        volSymmTensorField SV2_;
        volScalarField muV1_;
        volScalarField mu0_;
        // surfaceSymmTensorField dSigmaPf_;

        // volTensorField epsilonP_;
        // volTensorField e_;
        // volTensorField hard_;

        // volSymmTensorField dS_;

        // volScalarField EField_;
        // volScalarField nuField_;

        scalar tau1_;
        scalar bakedForTau_;
        scalar bakedForSV_;
        scalar tau2_;
        scalar tGelat_;
        // scalar alphaBiot_;

        dimensionedScalar muInfRaw_;
        dimensionedScalar lambdaInfRaw_;
        dimensionedScalar muV1Raw_;
        dimensionedScalar etaRef_;
        dimensionedScalar muV2Raw_;
        dimensionedScalar lambdaVRaw_;
        dimensionedScalar muInfBaked_;
        dimensionedScalar lambdaInfBaked_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        viscoBreadNic(const viscoBreadNic&);

        //- Disallow default bitwise assignment
        void operator=(const viscoBreadNic&);

        //- Make the J field
        void makeJ();

        //- Return a reference to the J field
        volScalarField& J();

        //- Make the Jf field
        void makeJf();

        //- Return a reference to the Jf field
        surfaceScalarField& Jf();

public:

    //- Runtime type information
    TypeName("viscoBreadNic");

    // Static data members


    // Constructors

        //- Construct from dictionary
        viscoBreadNic
        (
            const word& name,
            const fvMesh& mesh,
            const dictionary& dict,
            const nonLinearGeometry::nonLinearType& nonLinGeom
        );


    // Destructor

        virtual ~viscoBreadNic();


    // Member Functions

        //- Return the implicit stiffness
        //  This is the diffusivity for the Laplacian term
        virtual tmp<volScalarField> impK() const;

        //- Update the stress
        virtual void correct(volSymmTensorField& sigma);

        //- Update the stress surface field
        virtual void correct(surfaceSymmTensorField& sigma);

        //- Return material residual i.e. a measured of how convergence of
        //  the material model
        virtual scalar residual();

        //- Update the yield stress: called at end of time-step
        virtual void updateTotalFields();

        //- Return the desired new time-step
        virtual scalar newDeltaT();

        //- Set restart: some mechanical laws may change the writeOpt of fields
        //  accordingly
        virtual void setRestart();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
