// chargeTransportEqn.H
Info<< "Solving Charge Transport Equations" << endl;

scalar dTc = T.value() - 273.15;
dimensionedScalar mScm("mScm", sigma_s.dimensions(), 0.1);

sigma_l_neg = mScm*((0.705*dTc + 55.042)*SOC_neg + (2.6176*dTc + 122.37));
sigma_l_pos = mScm*((1.8*dTc + 93.503)*SOC_pos + (4.6713*dTc + 172.07));

volScalarField sigma_l_eff
(
    "sigma_l_eff",
    pow(epsE, 1.5)*(negSide*sigma_l_neg + posSide*sigma_l_pos) + memb*sigma_m
);
volScalarField sigma_s_eff
(
    "sigma_s_eff",
    elec*pow(1.0 - epsE, 1.5)*sigma_s + dimensionedScalar(sigma_s.dimensions(), 1e-5)
);

volScalarField iV("iV", i_neg + i_pos);
volScalarField gV("gV", g_neg + g_pos);
volScalarField phi_l0("phi_l0", phi_l);

fvScalarMatrix phi_lEqn
(
    - fvm::laplacian(sigma_l_eff, phi_l) + fvm::Sp(gV, phi_l)
   ==
    - iV + gV*phi_l0
);
phi_lEqn.relax();
chemRes = max(chemRes, phi_lEqn.solve().initialResidual());

fvScalarMatrix phi_sEqn
(
    - fvm::laplacian(sigma_s_eff, phi_s) + fvm::Sp(gV, phi_s)
   ==
      iV + gV*phi_s + gV*(phi_l - phi_l0)
);

phi_sEqn.relax();
chemRes = max(chemRes, phi_sEqn.solve().initialResidual());
