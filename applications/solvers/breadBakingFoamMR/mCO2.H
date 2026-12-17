// -- fermentation source (kg/m3/s)
// mCO2 = R0*alphaD0*(rhoSScalar/dummyRho*(1 + moisture))*Foam::exp(-Foam::pow((T - Tm) / deltaT, 2));
mCO2 = R0*Foam::exp(-Foam::pow((T - Tm) / deltaT, 2));
if (zhang == 1)
{
    mCO2 = dimensionedScalar("R0", dimMass / dimVolume / dimTime, 0.347e-4) * T / T;
    forAll(mCO2, cellI)
    {
        if (T[cellI] > (50 + 273))
        {
            mCO2[cellI] = 0;
        }
        else if (T[cellI] < (40 + 273))
        {
            continue;
        }
        else
        {
            mCO2[cellI] = mCO2[cellI] * ((-1.0 / 10.0) * (T[cellI] - 273) + 5);
        }
    }
}
mCO2.correctBoundaryConditions();