// electrochemistryEqn.H
Info<< "Calculating Electrochemistry (Butler-Volmer overpotentials & current densities)" << endl;

// Specific surface area of the electrode (a = 4(1-eps)/df)
volScalarField a_surf = 4.0 * (1.0 - eps) / df;


volScalarField cV2_safe = max(c_V2, tinyConc);
volScalarField cV3_safe = max(c_V3, tinyConc);
volScalarField cV4_safe = max(c_V4, tinyConc);
volScalarField cV5_safe = max(c_V5, tinyConc);
volScalarField cH_safe  = max(c_H, tinyConc);

// Equilibrium Potentials (Nernst Equations) using safe concentrations
volScalarField nernst_arg_neg = cV3_safe / cV2_safe;
volScalarField E_eq_neg = E0_neg + (R * T / F) * log(nernst_arg_neg);

volScalarField nernst_arg_pos = (cV5_safe * sqr(cH_safe)) / (cV4_safe * sqr(C_ref));
volScalarField E_eq_pos = E0_pos + (R * T / F) * log(nernst_arg_pos);

volScalarField eta_neg("eta_neg", phi_s - phi_l - E_eq_neg);
volScalarField eta_pos("eta_pos", phi_s - phi_l - E_eq_pos);

volScalarField km
(
    "km",
    max(kmCoeff * pow(mag(U)/Uunit, kmExp)*Uunit, kmMin)
);

// negative electrode

volScalarField ea_neg(exp( alphaA*FbyRT*eta_neg));
volScalarField ec_neg(exp(-alphaC*FbyRT*eta_neg));
volScalarField A_neg(k0_neg/km*sqrt(cV3_safe/cV2_safe)*ea_neg);
volScalarField B_neg(k0_neg/km*sqrt(cV2_safe/cV3_safe)*ec_neg);
volScalarField den_neg(1.0 + A_neg + B_neg);
volScalarField i0_neg(negE*a_surf*F*k0_neg*sqrt(cV2_safe*cV3_safe));

i_neg = i0_neg*(ec_neg - ea_neg)/den_neg;
volScalarField g_neg(i0_neg*FbyRT*(alphaA*ea_neg + alphaC*ec_neg)/den_neg);

// positive electrode

volScalarField ea_pos(exp( alphaA*FbyRT*eta_pos));
volScalarField ec_pos(exp(-alphaC*FbyRT*eta_pos));
volScalarField A_pos(k0_pos/km*sqrt(cV5_safe/cV4_safe)*ea_pos);
volScalarField B_pos(k0_pos/km*sqrt(cV4_safe/cV5_safe)*ec_pos);
volScalarField den_pos(1.0 + A_pos + B_pos);
volScalarField i0_pos(posE*a_surf*F*k0_pos*sqrt(cV4_safe*cV5_safe));

i_pos = i0_pos*(ec_pos - ea_pos)/den_pos;
volScalarField g_pos(i0_pos*FbyRT*(alphaA*ea_pos + alphaC*ec_pos)/den_pos);


