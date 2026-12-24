// UEqn.H //

volScalarField nuEff("nuEff", nu/epsE);

fvVectorMatrix UEqn
(
    fvm::div(phi, U)
  - fvm::laplacian(nuEff, U)
  - fvc::div(nuEff*dev2(Foam::T(fvc::grad(U))))
 ==
    fvOptions(U)
);

UEqn.relax();
fvOptions.constrain(UEqn);

if (simple.momentumPredictor())
{
    solve(UEqn == -fvc::grad(p));
    fvOptions.correct(U);
}
