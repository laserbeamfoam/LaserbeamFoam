/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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
    laserbeamFoam

Group
    grpMultiphaseSolvers

Description
    Ray-Tracing heat source implementation with two phase incompressible VoF
    description of the metallic substrate and shielding gas phase,
    with optional mesh motion and mesh topology changes including adaptive
    re-meshing.
Authors

    Tom Flint, UoM.
    Philip Cardiff, UCD.
    Gowthaman Parivendhan, UCD.
    Joe Robson, UoM.
    Petar Cosic, UCD
    Simon Rodriguez, UCD

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "isoAdvection.H"
#include "CMULES.H"
#include "EulerDdtScheme.H"
#include "localEulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"
#include "immiscibleIncompressibleTwoPhaseMixture.H"
#include "incompressibleInterPhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "CorrectPhi.H"
#include "fvcSmooth.H"
#include "dynamicRefineFvMesh.H"

#include "Polynomial.H"
#include "temperatureTable.H"
#include "laserHeatSource.H"
#include "mthdModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Solver for two incompressible, immiscible fluids with heat"
        " transfer, using VOF phase-fraction based interface capturing,"
        " and a ray-tracing laser heat source.\n"
        "With optional mesh motion and mesh topology changes including"
        " adaptive re-meshing, and an optional thermal-only mode for long"
        " laser pauses."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "MULES/createAlphaFluxes.H"
    #include "initCorrectPhi.H"
    #include "createUfIfPresent.H"
    #include "longPause/createLongPauseControls.H"

    if (interfaceTrackingScheme == "MULES")
    {
        if (!LTS)
        {
            #include "MULES/CourantNo.H"
            #include "setInitialDeltaT.H"
        }
    }
    else if (interfaceTrackingScheme == "isoAdvector")
    {
        #include "isoAdvector/porousCourantNo.H"
        #include "setInitialDeltaT.H"
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    Info<< "\nStarting time loop\n" << endl;

    // Set when the end time is reached in the thermal mode of longPause
    bool endReached = false;

    if (longPauseActive)
    {
        #include "longPause/longPause.H"
    }

    while (!endReached && runTime.run())
    {
        #include "readControls.H"
        #include "readDyMControls.H"

        if (interfaceTrackingScheme == "MULES")
        {
            if (LTS)
            {
                #include "MULES/setRDeltaT.H"
            }
            else
            {
                #include "MULES/CourantNo.H"
                #include "MULES/alphaCourantNo.H"
                #include "MULES/setDeltaT.H"
            }
        }
        else if (interfaceTrackingScheme == "isoAdvector")
        {
            #include "isoAdvector/porousCourantNo.H"
            #include "isoAdvector/porousAlphaCourantNo.H"
            #include "isoAdvector/setDeltaT.H"
        }

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {

            if (interfaceTrackingScheme == "MULES")
            {
                #include "MULES/firstIter.H"
                #include "MULES/alphaControls.H"
                #include "MULES/alphaEqnSubCycle.H"
            }
            else if (interfaceTrackingScheme == "isoAdvector")
            {
                #include "isoAdvector/firstIter.H"
                #include "isoAdvector/alphaControls.H"
                #include "isoAdvector/alphaEqnSubCycle.H"
            }

            #include "updateProps.H"

            // Update the laser deposition field
            laser.updateDeposition
            (
                alpha_filtered, n_filtered, electrical_resistivity
            );

            // With isoAdvector the mixture is already corrected at the end of
            // the alpha transport, and on the first outer corrector nothing it
            // depends on (alpha, U) has changed since then, so a second
            // correction gives the same values. This assumes that the
            // correction is idempotent, which holds for the mixtures and
            // boundary conditions used by laserbeamFoam, but not strictly with
            // contact-angle boundary conditions (the alpha boundary gradient
            // is updated at each call) or with a viscosity model whose
            // correction is not idempotent. The temperatureTable viscosity
            // model is idempotent: it only depends on T, which does not
            // change between the alpha transport and the first corrector
            if
            (
                interfaceTrackingScheme != "isoAdvector"
             || !pimple.firstIter()
            )
            {
                mixture.correct();
            }

            if (pimple.frozenFlow())
            {
                continue;
            }

            #include "UEqn.H"
            if (mthd.valid())
            {
                mthd->solve(phi, U);
            }
            #include "TEqn.H"

            // The surface tension force depends on the interface and the
            // damper and, with a temperature-dependent surface tension model,
            // on the temperature, none of which change in the pressure
            // corrector loop: calculate it once here, after the energy
            // equation, rather than in every corrector
            const surfaceScalarField surfaceTensionForce
            (
                mixture.surfaceTensionForce()*fvc::interpolate(damper)
            );

            // rAU, its face interpolate and the ddtCorr flux depend on the
            // momentum matrix and on the fields of the previous time step
            // (for the ddt schemes allowed by checkDdtCorrScheme.H), none of
            // which change in the pressure corrector loop: calculate them
            // once here rather than in every corrector
            if (correctPhi)
            {
                rAU.ref() = 1.0/UEqn.A();
            }
            else
            {
                rAU = 1.0/UEqn.A();
            }

            const surfaceScalarField rAUf("rAUf", fvc::interpolate(rAU()));

            #include "checkDdtCorrScheme.H"

            const surfaceScalarField phiDdtCorr
            (
                MRF.zeroFilter
                (
                    fvc::interpolate(rho*rAU())*fvc::ddtCorr(U, phi, Uf)
                )
            );

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (!correctPhi)
            {
                rAU.clear();
            }

            if (pimple.turbCorr())
            {
                turbulence->correct();
            }
        }

        // Update instantaneous liquid metal indicator
        const volScalarField& alphaMetal =
            mesh.lookupObject<volScalarField>("alpha.metal");
        liquidMetalCells = pos(alphaMetal - 0.5)*pos(epsilon1 - 0.5);

        runTime.write();

        // Write the final time also when it is not a write time, while the
        // fields of the function objects (e.g. meltPoolHistory) still exist
        if
        (
            runTime.value()
          > runTime.endTime().value() - 0.5*runTime.deltaTValue()
         && !runTime.writeTime()
        )
        {
            runTime.writeNow();
        }

        // Write ray paths to VTK files
        if (runTime.outputTime())
        {
            laser.writeRayPathsToVTK();
            laser.writeRayPathVTKSeriesFile();
        }

        runTime.printExecutionTime(Info);

        if (longPauseActive)
        {
            #include "longPause/longPause.H"
        }
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
