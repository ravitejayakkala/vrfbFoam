// fluidPropertiesEqn.H
Info<< "Calculating fluid properties (rho, mu, nu)" << endl;

dimensionedScalar smallConc("smallConc", dimMoles/dimVolume, VSMALL);

// local SOC (used for mu_neg here, and for sigma_l and D later)
SOC_neg = c_V2/(c_V2 + c_V3 + smallConc);
SOC_pos = c_V5/(c_V4 + c_V5 + smallConc);

// densities, (g/ml -> kg/m3)
dimensionedScalar rho_neg("rho_neg", dimDensity, 1000.0*(-0.0006*(T.value() - T_ref.value()) + 1.3686));
dimensionedScalar rho_pos("rho_pos", dimDensity, 1000.0*(-0.0006*(T.value() - T_ref.value()) + 1.3447));

// dynamic viscosities, (mPa s -> Pa s)
scalar mu_pos_val = 1e-3*4.5*(rho_pos.value()/1000.0)*std::exp(-0.06*(T.value() - T_0.value()) + 1.6);
dimensionedScalar mu_pos("mu_pos", dimDynamicViscosity, mu_pos_val);

volScalarField mu_neg
(
    "mu_neg",
    dimensionedScalar("mu_unit", dimDynamicViscosity, 1e-3)
   *(
        8.0*(rho_neg.value()/1000.0)*std::exp(-0.055*(T.value() - T_0.value()) + 1.4)*(1.0 - SOC_neg)
      + (mu_pos_val/1e-3)*SOC_neg
    )
);

// kinematic viscosity by zone
nu = negSide*mu_neg/rho_neg + (1.0 - negSide)*mu_pos/rho_pos;
