// speciesTransportEqn.H
Info<< "Solving Nernst-Planck Species Transport Equations" << endl;

dimensionedScalar Dunit("Dunit", dimViscosity, 1e-4);
volScalarField D_neg_eff
(
    "D_neg_eff",
    pow(epsE, 1.5) * Dunit * exp(-2713.09/dimlessT - 5.67 * (1 - 0.14 * SOC_neg - 0.61 * sqr(SOC_neg)))
);

volScalarField D_pos_eff
(
    "D_pos_eff",
    pow(epsE, 1.5) * Dunit * exp(-4122.59/dimlessT - 1.04 * (1 + 1.27 * SOC_pos - 5.87 * sqr(SOC_pos)))
);

volScalarField D_H_eff
(
    "D_H_eff",
    pow(epsE, 1.5) * D_H
);

volScalarField D_SO4_eff
(
    "D_SO4_eff",
    pow(epsE, 1.5) * D_SO4
);

surfaceScalarField gradPhiLf(openFace*fvc::snGrad(phi_l)*mesh.magSf());

auto phiMig = [&](const scalar z, const volScalarField& D)
{
    return surfaceScalarField("phiMig", -z * FbyRT * fvc::interpolate(D) * gradPhiLf);
};

{
    volScalarField S_V2("S_V2", i_neg/F);
    fvScalarMatrix c_V2Eqn
    (
        fvm::div(phi, c_V2)
      + fvm::div(phiMig(2, D_neg_eff), c_V2)
      - fvm::laplacian(openFace*fvc::interpolate(D_neg_eff), c_V2)
      + fvm::SuSp(-S_V2 / max(c_V2, tinyConc), c_V2)
     ==
        fvOptions(c_V2)
    );
    c_V2Eqn.relax();
    fvOptions.constrain(c_V2Eqn);
    chemRes = max(chemRes, c_V2Eqn.solve().initialResidual());

    volScalarField S_V3("S_V3", -i_neg/F);
    fvScalarMatrix c_V3Eqn
    (
        fvm::div(phi, c_V3)
      + fvm::div(phiMig(3, D_neg_eff), c_V3)
      - fvm::laplacian(openFace*fvc::interpolate(D_neg_eff), c_V3)
      + fvm::SuSp(-S_V3 / max(c_V3, tinyConc), c_V3)
     ==
        fvOptions(c_V3)
    );
    c_V3Eqn.relax();
    fvOptions.constrain(c_V3Eqn);
    chemRes = max(chemRes, c_V3Eqn.solve().initialResidual());

    volScalarField S_V4("S_V4", i_pos/F);
    fvScalarMatrix c_V4Eqn
    (
        fvm::div(phi, c_V4)
      + fvm::div(phiMig(2, D_pos_eff), c_V4)
      - fvm::laplacian(openFace*fvc::interpolate(D_pos_eff), c_V4)
      + fvm::SuSp(-S_V4 / max(c_V4, tinyConc), c_V4)
     ==
        fvOptions(c_V4)
    );
    c_V4Eqn.relax();
    fvOptions.constrain(c_V4Eqn);
    chemRes = max(chemRes, c_V4Eqn.solve().initialResidual());

    volScalarField S_V5("S_V5", -i_pos/F);
    fvScalarMatrix c_V5Eqn
    (
        fvm::div(phi, c_V5)
      + fvm::div(phiMig(1, D_pos_eff), c_V5)
      - fvm::laplacian(openFace*fvc::interpolate(D_pos_eff), c_V5)
      + fvm::SuSp(-S_V5 / max(c_V5, tinyConc), c_V5)
     ==
        fvOptions(c_V5)
    );
    c_V5Eqn.relax();
    fvOptions.constrain(c_V5Eqn);
    chemRes = max(chemRes, c_V5Eqn.solve().initialResidual());

    volScalarField S_H("S_H", -2*i_pos/F);
    fvScalarMatrix c_HEqn
    (
        fvm::div(phi, c_H)
      + fvm::div(phiMig(1, D_H_eff), c_H)
      - fvm::laplacian(openFace*fvc::interpolate(D_H_eff), c_H)
      + fvm::SuSp(-S_H / max(c_H, tinyConc), c_H)
     ==
        fvOptions(c_H)
    );
    c_HEqn.relax();
    fvOptions.constrain(c_HEqn);
    chemRes = max(chemRes, c_HEqn.solve().initialResidual());

    fvScalarMatrix c_SO4Eqn
    (
        fvm::div(phi, c_SO4)
      + fvm::div(phiMig(-2, D_SO4_eff), c_SO4)
      - fvm::laplacian(openFace*fvc::interpolate(D_SO4_eff), c_SO4)
     ==
        fvOptions(c_SO4)
    );
    c_SO4Eqn.relax();
    fvOptions.constrain(c_SO4Eqn);
    chemRes = max(chemRes, c_SO4Eqn.solve().initialResidual());

}

