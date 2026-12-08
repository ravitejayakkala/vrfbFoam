Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field eps (porosity)\n" << endl;
volScalarField eps
(
    IOobject
    (
        "eps",
	runTime.timeName(),
	mesh,
	IOobject::MUST_READ,
	IOobject::AUTO_WRITE
    ),
    mesh
);

auto zoneMask = [&](const word& zoneName) -> tmp<volScalarField>
{
    label zonei = mesh.cellZones().findZoneID(zoneName);
    if (zonei < 0)
    {
        FatalErrorInFunction
	    << "cellZone " << zoneName << " not found" << exit(FatalError);
    }

    tmp<volScalarField> tmask
    (
        new volScalarField
	(
	    IOobject(zoneName + "Mask", runTime.timeName(), mesh),
	    mesh,
	    dimensionedScalar(dimless, Zero),
	    zeroGradientFvPatchScalarField::typeName
	)
    );

    volScalarField& mask = tmask.ref();
    for (const label celli : mesh.cellZones()[zonei])
    {
        mask[celli] = 1.0;
    }
    mask.correctBoundaryConditions();
    return tmask;
};

volScalarField negE(zoneMask("negElectrode"));
volScalarField posE(zoneMask("posElectrode"));
volScalarField memb(zoneMask("membrane"));
volScalarField elec("elec", negE + posE);
volScalarField negSide("negSide", negE + zoneMask("negChannel"));
volScalarField posSide("posSide", posE + zoneMask("posChannel"));

volScalarField epsE("epsE", elec*eps + (1.0 - elec));

surfaceScalarField openFace
(
    "openFace",
    neg(fvc::interpolate(memb) - dimensionedScalar(dimless, 1e-6))
);

Info<< "Reading ionic potential phi_l\n" << endl;
volScalarField phi_l
(
    IOobject
    (
        "phi_l",
	runTime.timeName(),
	mesh,
	IOobject::MUST_READ,
	IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading electronic potential phi_s\n" << endl;
volScalarField phi_s
(
    IOobject
    (
        "phi_s",
	runTime.timeName(),
	mesh,
	IOobject::MUST_READ,
	IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading vanadium species concentrations (V2, V3, V4, V5)\n" << endl;
volScalarField c_V2
(
    IOobject
    (
        "c_V2",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField c_V3
(
    IOobject
    (
        "c_V3",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField c_V4
(
    IOobject
    (
        "c_V4",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField c_V5
(
    IOobject
    (
        "c_V5",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading proton and sulfate concentrations\n" << endl;
volScalarField c_H
(
    IOobject
    (
        "c_H",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField c_SO4
(
    IOobject
    (
        "c_SO4",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"
#include "readVRFBProperties.H"

volScalarField nu
(
    IOobject
    (
        "nu",
	runTime.timeName(),
	mesh,
	IOobject::NO_READ,
	IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar(dimViscosity, 1e-06)
);

Info<< "Creating fields for local SOC and conductivities\n" << endl;
volScalarField SOC_neg
(
    IOobject
    (
        "SOC_neg",
	runTime.timeName(),
	mesh,
	IOobject::NO_READ,
	IOobject::AUTO_WRITE
    ),
    c_V2 / (c_V2 + c_V3 + dimensionedScalar("small", dimMoles/dimVolume, VSMALL))
);

volScalarField SOC_pos
(
    IOobject
    (
        "SOC_pos",
	runTime.timeName(),
	mesh,
	IOobject::NO_READ,
	IOobject::AUTO_WRITE
    ),
    c_V5 / (c_V4 + c_V5 + dimensionedScalar("small", dimMoles/dimVolume, VSMALL))
);

volScalarField sigma_l_neg
(
    IOobject
    (
        "sigma_l_neg",
	runTime.timeName(),
	mesh,
	IOobject::NO_READ,
	IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet(-1, -3, 3, 0, 0, 2, 0), 0.0)
);

volScalarField sigma_l_pos
(
    IOobject
    (
        "sigma_l_pos",
	runTime.timeName(),
	mesh,
	IOobject::NO_READ,
	IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet(-1, -3, 3, 0, 0, 2, 0), 0.0)
);

// Source terms for Butler-Volmer currents
volScalarField i_neg
(
    IOobject
    (
        "i_neg",
	runTime.timeName(),
	mesh,
	IOobject::NO_READ,
	IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet(0, -3, 0, 0, 0, 1, 0), 0.0)
);

volScalarField i_pos
(
    IOobject
    (
        "i_pos",
	runTime.timeName(),
	mesh,
	IOobject::NO_READ,
	IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet(0, -3, 0, 0, 0, 1, 0), 0.0)
);

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell(p, simple.dict(), pRefCell, pRefValue);
mesh.setFluxRequired(p.name());

