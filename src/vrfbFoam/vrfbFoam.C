/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    vrfbFoam

Description
    Steady-state, isothermal solver for the flow, species transport, charge
    transport and electrochemistry of an all-vanadium redox flow battery (VRFB)
    in discharge operation. Potentiostatic or galvanostatic, depending on the
    boundary condition of phi_s.

    Derived from simpleFoam (OpenFOAM v2412) and modified in 2026.

    \heading Solver details
    The solver uses the SIMPLE algorithm to solve the continuity equation:

        \f[
            \div \vec{U} = 0
        \f]

    and momentum equation:

        \f[
            \div \left( \vec{U} \vec{U} \right) - \div \gvec{R}
          = - \grad p + \vec{S}_U
        \f]

    Where:
    \vartable
        \vec{U} | Velocity
        p       | Pressure
        \vec{R} | Stress tensor
        \vec{S}_U | Momentum source
    \endvartable

    \heading Required fields
    \plaintable
        U       | Velocity [m/s]
        p       | Kinematic pressure, p/rho [m2/s2]
        eps     | Porosity [-]
        phi_l   | Ionic potential [V]
        phi_s   | Electronic potential [V]
        c_V2, c_V3, c_V4, c_V5, c_H, c_SO4 | Concentrations [mol/m3]
    \endplaintable

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "simpleControl.H"
#include "fvOptions.H"
#include "OFstream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"
    #include "createFvOptions.H"
    #include "initContinuityErrs.H"


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    dictionary& polDict = vrfbProperties.subDict("polarization");
    word polPatchName(polDict.get<word>("patch"));
    label polPatchi = mesh.boundaryMesh().findPatchID(polPatchName);
    if (polPatchi < 0)
    {
        FatalErrorInFunction
	    << "polarization patch " << polPatchName << " not found"
	    << exit(FatalError);
    }

    scalarList voltages(polDict.get<scalarList>("voltages"));

    // a voltage can only be imposed on a fixedValue patch (potentiostatic mode)
    if (voltages.size() && !phi_s.boundaryField()[polPatchi].fixesValue())
    {
        FatalErrorInFunction
            << "voltages is not empty, but phi_s on patch " << polPatchName
            << " is not fixedValue. Use voltages (); in galvanostatic mode"
            << exit(FatalError);
    }

    label vIndex = -1;          // -1: the V_work set in 0.orig/phi_s
    label levelStart = -1;      // iteration at which the current level started
    scalar i_check = 0;         // current density at the last check [mA/cm2]

    autoPtr<OFstream> polFile;
    if (Pstream::master())
    {
        polFile.reset(new OFstream(runTime.globalPath()/"polarization.dat"));
	polFile()
	    << "V_work[V] I[A] i[mA/cm2] imbalance[mA/cm2] iterations "
	    << "converged timeDir" << endl;
    }

    Info<< "\nStarting iteration loop\n" << endl;

    while (simple.loop())
    {
        Info<< "Iteration = " << runTime.timeName() << nl << endl;

	const dictionary& sDict = simple.dict();
	label nFlowIter   = sDict.getOrDefault<label>("nFlowIter", 500);
	label flowUpdate  = sDict.getOrDefault<label>("flowUpdateInterval", 50);
	label nChemIter   = sDict.getOrDefault<label>("nChemIter", 1);
	label nPotCorr    = sDict.getOrDefault<label>("nPotCorr", 3);

	label iter  = runTime.timeIndex();
	bool chemOn = (iter > nFlowIter);
	bool flowOn =
	    !chemOn || (flowUpdate > 0 && (iter - nFlowIter) % flowUpdate == 0);

	if (flowOn)
	{
	    #include "fluidPropertiesEqn.H"
	    #include "UEqn.H"
	    #include "pEqn.H"
	}

        scalar chemRes = 0;     // max initial residual of phi_l, phi_s, c_*

        if (chemOn)
        {
            if (levelStart < 0)
            {
                levelStart = iter - 1;
            }

            for (label cIter = 0; cIter < nChemIter; ++cIter)
            {
                // local SOC for sigma_l (Eqs. 21-22) and D (Eqs. 13-14)
                SOC_neg = c_V2/(c_V2 + c_V3 + tinyConc);
                SOC_pos = c_V5/(c_V4 + c_V5 + tinyConc);

                // potentials respond globally and fast: sub-iterate them
                for (label pIter = 0; pIter < nPotCorr; ++pIter)
                {
                    #include "electrochemistryEqn.H"
                    #include "chargeTransportEqn.H"
                }

                // refresh i with the new potentials, then transport species
                #include "electrochemistryEqn.H"
                #include "speciesTransportEqn.H"
            }

            // ---- currents and convergence of this voltage level
            scalar I_pos = gSum(i_pos.primitiveField()*mesh.V());
            scalar I_neg = gSum(i_neg.primitiveField()*mesh.V());
            scalar i_cd  = 0.1*I_pos/A_active.value();              // [mA/cm2]
            scalar i_imb = 0.1*mag(I_pos + I_neg)/A_active.value(); // [mA/cm2]
            // area average: phi_s is not uniform on the rib in galvanostatic mode
            const scalarField& magSfPol = mesh.magSf().boundaryField()[polPatchi];
            scalar Vwork =
                gSum(phi_s.boundaryField()[polPatchi]*magSfPol)/gSum(magSfPol);

            Info<< "V_work = " << Vwork << " V,  I = " << I_pos << " A,  i = " << i_cd
                << " mA/cm2,  imbalance = " << i_imb << " mA/cm2,  chemRes = " << chemRes
                << endl;

            const dictionary& conv = sDict.subDict("convergence");
            label nLevel = iter - levelStart;

            if (nLevel % conv.getOrDefault<label>("checkInterval", 10) == 0)
            {
                scalar iAbsTol = conv.get<scalar>("iAbsTol");
                bool converged =
                    nLevel >= conv.get<label>("minIter")
                 && chemRes < conv.get<scalar>("resTol")
                 && mag(i_cd - i_check) < max(conv.get<scalar>("currentTol")*mag(i_cd), iAbsTol)
                 && i_imb < max(conv.get<scalar>("balanceTol")*mag(i_cd), iAbsTol);

                i_check = i_cd;

                if (converged || nLevel >= conv.get<label>("maxIter"))
                {
                    if (!converged)
                    {
                        WarningInFunction
                            << "V_work = " << Vwork << " V not converged after "
                            << nLevel << " iterations" << endl;
                    }

                    if (Pstream::master())
                    {
                        polFile()
                            << Vwork << "  " << I_pos << "  " << i_cd << "  " << i_imb
                            << "  " << nLevel << "  " << converged
                            << "  " << runTime.timeName() << endl;
                    }
                    runTime.writeNow();

                    if (++vIndex < voltages.size())
                    {
                        phi_s.boundaryFieldRef()[polPatchi] == voltages[vIndex];
                        levelStart = iter;
                        Info<< nl << ">>> V_work -> " << voltages[vIndex] << " V"
                            << nl << endl;
                    }
                    else
                    {
                        Info<< nl << "Polarisation sweep finished" << nl << endl;
                        runTime.writeAndEnd();
                    }
                }
            }
        }

        runTime.write();
        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s\n\n" << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //
