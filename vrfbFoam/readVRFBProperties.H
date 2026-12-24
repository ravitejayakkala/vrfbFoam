Info<< "Reading VRFB transport and physical properties\n" << endl;

IOdictionary vrfbProperties
(
    IOobject
    (
        "vrfbProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

dictionary& kineticsDict     = vrfbProperties.subDict("kinetics");
dictionary& massTransferDict = vrfbProperties.subDict("massTransfer");

// ---- dimension sets
dimensionSet dimVoltage(1, 2, -3, 0, 0, -1, 0);         // V
dimensionSet dimConductivity(-1, -3, 3, 0, 0, 2, 0);    // S/m
dimensionSet dimEntropy(1, 2, -2, -1, -1, 0, 0);        // J/(mol K)
dimensionSet dimConc(dimMoles/dimVolume);               // mol/m3

// ---- fundamental constants, correlation reference temperatures
dimensionedScalar F("F", dimensionSet(0, 0, 1, 0, -1, 1, 0), 96485.0);
dimensionedScalar R("R", dimEntropy, 8.314);
dimensionedScalar T_ref("T_ref", dimTemperature, 298.15);
dimensionedScalar T_0("T_0", dimTemperature, 273.15);

// ---- operating condition, geometry
dimensionedScalar T("T", dimTemperature, vrfbProperties);
dimensionedScalar df("df", dimLength, vrfbProperties);
dimensionedScalar A_active("A_active", dimArea, vrfbProperties);

// ---- conductivities, diffusivities
dimensionedScalar sigma_s("sigma_s", dimConductivity, vrfbProperties);
dimensionedScalar sigma_m("sigma_m", dimConductivity, vrfbProperties);
dimensionedScalar D_H("D_H", dimViscosity, vrfbProperties);
dimensionedScalar D_SO4("D_SO4", dimViscosity, vrfbProperties);

// ---- reaction kinetics
dimensionedScalar E0_neg_ref("E0_neg_ref", dimVoltage, kineticsDict);
dimensionedScalar E0_pos_ref("E0_pos_ref", dimVoltage, kineticsDict);
dimensionedScalar dS_neg("dS_neg", dimEntropy, kineticsDict);
dimensionedScalar dS_pos("dS_pos", dimEntropy, kineticsDict);
dimensionedScalar k0_neg_ref("k0_neg_ref", dimVelocity, kineticsDict);
dimensionedScalar k0_pos_ref("k0_pos_ref", dimVelocity, kineticsDict);
dimensionedScalar C_ref("C_ref", dimConc, kineticsDict);
scalar alphaA = kineticsDict.get<scalar>("alphaA");
scalar alphaC = kineticsDict.get<scalar>("alphaC");

// ---- local mass transfer, km = coeff*|U|^exponent
scalar kmCoeff = massTransferDict.get<scalar>("coeff");
scalar kmExp   = massTransferDict.get<scalar>("exponent");
dimensionedScalar kmMin("kmMin", dimVelocity, massTransferDict);

// ---- floor used only inside log()/sqrt()
dimensionedScalar tinyConc("tinyConc", dimConc, vrfbProperties);

// ---- temperature-dependent constants
dimensionedScalar E0_neg("E0_neg", E0_neg_ref + dS_neg/F*(T - T_ref));
dimensionedScalar E0_pos("E0_pos", E0_pos_ref + dS_pos/F*(T - T_ref));
dimensionedScalar k0_neg("k0_neg", k0_neg_ref*exp(F*E0_neg/R*(1.0/T_ref - 1.0/T)));
dimensionedScalar k0_pos("k0_pos", k0_pos_ref*exp(F*E0_pos/R*(1.0/T_ref - 1.0/T)));
dimensionedScalar FbyRT("FbyRT", F/(R*T));
dimensionedScalar dimlessT("dimlessT", dimless, T.value());
dimensionedScalar Uunit("Uunit", dimVelocity, 1.0);

Info<< "    E0_neg = " << E0_neg.value() << " V,  E0_pos = " << E0_pos.value() << " V" << nl
    << "    k0_neg = " << k0_neg.value() << " m/s,  k0_pos = " << k0_pos.value() << " m/s"
    << nl << endl;

