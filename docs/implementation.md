# Implementation

`vrfbFoam` is derived from `simpleFoam`. The SIMPLE pressure–velocity coupling is kept, the turbulence model is removed, and the electrochemistry, charge and species equations are added as include files.

| File | Content |
|------|---------|
| `vrfbFoam.C` | Iteration loop, cell current, convergence check, voltage sweep |
| `createFields.H` | Fields, zone masks, porosity and membrane face mask |
| `readVRFBProperties.H` | Constants from `constant/vrfbProperties`; E⁰(T) and k⁰(T) |
| `fluidPropertiesEqn.H` | Density and viscosity |
| `UEqn.H`, `pEqn.H` | Momentum and pressure |
| `electrochemistryEqn.H` | Nernst potentials, overpotentials, Butler–Volmer currents |
| `chargeTransportEqn.H` | Ionic and electronic potentials |
| `speciesTransportEqn.H` | Nernst–Planck equations of the six species |

## Solution algorithm

<img src="figures/algorithm.png" width="560" alt="Flow chart of the vrfbFoam iteration loop">

1. The first `nFlowIter` iterations solve the flow only.
2. The electrochemistry is then switched on, and the flow is updated every `flowUpdateInterval` iterations, because the negative electrolyte viscosity depends on the SOC.
3. In each iteration, the Butler–Volmer and potential equations are sub-iterated `nPotCorr` times. The species equations are then solved once.
4. Every `checkInterval` iterations the convergence is checked. A converged level is written to `polarization.dat`, and the next voltage in the list is applied.

A level is converged when all of these hold:

- at least `minIter` iterations have been made at this level;
- the largest initial residual of the potential and species equations is below `resTol`;
- the change of current density since the last check is below max(`currentTol`·|i|, `iAbsTol`);
- the charge imbalance |I_pos + I_neg|/A_active is below max(`balanceTol`·|i|, `iAbsTol`).

If `maxIter` is reached first, the solver prints a warning, writes the level with `converged` = 0, and moves on.

## Regions on one mesh

The cell is one mesh with five cellZones: `negChannel`, `negElectrode`, `membrane`, `posElectrode` and `posChannel`. `createFields.H` turns them into 0/1 mask fields, which restrict a property or source to its region.

- `epsE` is the porosity in the electrodes and 1 elsewhere, so the same expressions hold in every zone.
- `openFace` is 0 on every face that touches the membrane. It multiplies the diffusion and migration fluxes, so no species crosses the membrane.
- `fvOptions` blocks the flow in the membrane with a large Darcy coefficient, and fixes the concentrations there to zero.

## Linearised reaction source

The current depends exponentially on the potentials, so it is linearised:

```math
g = i_0\frac{F}{RT}\,\frac{\alpha_a e_a+\alpha_c e_c}{1+A+B}\ \ge 0
```

```math
-\nabla\cdot\left(\sigma_l^{eff}\nabla\phi_l\right)+g\,\phi_l = -i^*+g\,\phi_l^*
```

```math
-\nabla\cdot\left(\sigma_s^{eff}\nabla\phi_s\right)+g\,\phi_s = i^*+g\,\phi_s^*+g\,(\phi_l-\phi_l^*)
```

- $g$: $-\partial i/\partial\eta$ with $(1+A+B)$ held constant [A/(m³ V)]
- superscript *: value from the previous sub-iteration

The $g \phi$ terms on the left are implicit (`fvm::Sp`). At convergence they cancel and the original equations are recovered.

## Species equations

- Migration is written as convection with a migration flux, `phiMig`, so its scheme is set in `fvSchemes` with `div(phiMig,c_V2)` and so on.
- The reaction source is added with `fvm::SuSp`. It is implicit when the species is consumed, which helps keep the concentration positive.
