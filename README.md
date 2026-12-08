# vrfbFoam

Developed by Ravi Teja Yakkala and Dr. Sreenivas Jayanti from the Department of Chemical Engineering of Indian Institute of Technology Madras (IIT Madras).

An OpenFOAM based solver built for simulations on all-Vanadium Redox Flow Batteries (VRFB), to systematically investigate the complex fluid-electrochemical coupling in an open-source numerical solver. vrfbFoam fully couples 3D CFD with species mass transport, charge conservation, and electrochemical kinetics at specified operating conditions.

## Overview

vrfbFoam is a steady-state, isothermal solver for the coupled flow, species transport and electrochemistry of an all-vanadium redox flow battery in
discharge operation. It implements the three-dimensional model of He et al. (2023) and is built on the SIMPLE structure of `simpleFoam`.

| Part        | Model |
|-------------|-------|
| Flow        | Navier–Stokes in the channels, Brinkman in the porous electrodes; Darcy term through `explicitPorositySource` (DarcyForchheimer) in `fvOptions`; Carman–Kozeny permeability |
| Species     | Nernst–Planck (convection, diffusion, migration) for V²⁺, V³⁺, VO²⁺, VO₂⁺, H⁺ and SO₄²⁻, with Bruggeman correction |
| Charge      | Ionic (φl) and electronic (φs) potentials with Newton-linearised reaction sources |
| Kinetics    | Butler–Volmer with local mass-transfer correction, closed form `i = i0 (ec − ea)/(1 + A + B)` |
| Temperature | Density, viscosity, conductivity and diffusivity of the electrolytes; standard potentials E⁰(T) and rate constants k⁰(T) |
| Membrane    | Meshed as a cellZone; flow blocked by a large Darcy coefficient; species fixed to zero |

**Main features**

- One mesh with five cellZones (`negChannel`, `negElectrode`, `membrane`, `posElectrode`, `posChannel`); region-specific physics through zone masks
- All model constants read at run time from `constant/vrfbProperties`, so no recompilation is needed for parameter studies
- Staged solution: flow first, then electrochemistry with sub-iterated potential equations
- Automatic polarisation sweep from the open-circuit voltage (OCV) down to 0.15 V in a single run, with a convergence check for each voltage level

## Repository structure

```
vrfbFoam/
├── src/vrfbFoam/             solver source (Make/, vrfbFoam.C, *.H)
└── tutorials/vrfbUnitCell/   unit-cell case (0.orig/, constant/, system/, Allrun, Allclean)
```

## Requirements

- OpenFOAM v2412 from openfoam.com (ESI-OpenCFD)

## Installation

```bash
git clone https://github.com/ravitejayakkala/vrfbFoam.git
cd vrfbFoam/src/vrfbFoam
wmake
```

The executable is placed in `$FOAM_USER_APPBIN`.

## Tutorial: vrfbUnitCell

The unit cell of an interdigitated flow field from He et al. (2023): a 2 mm × 16 mm active electrode area, with half an inflow channel and half an outflow channel on each side, and 236 800 hexahedral cells.

Base case: T = 298.15 K, Q_in = 30 ml/min, SOC_in = 0.5, porosity 0.9, fibre diameter 10 µm, electrode thickness 1 mm.

```bash
cp -r tutorials/vrfbUnitCell $FOAM_RUN/
cd $FOAM_RUN/vrfbUnitCell
./Allrun
```

`Allrun` runs `blockMesh`, `checkMesh`, `setFields` and `vrfbFoam`. To run in parallel (8 cores, scotch), run the solver step yourself instead:

```bash
decomposePar
mpirun -np 8 vrfbFoam -parallel > log.vrfbFoam 2>&1
reconstructPar
```

**Changing the operating point**

| What                                    | Where |
|-----------------------------------------|-------|
| Temperature, inlet SOC, vanadium concentration, flow rate | `constant/operatingConditions` |
| Porosity, fibre diameter, Carman–Kozeny constant | `constant/electrodeParameters` |
| Channel, electrode and membrane dimensions, mesh resolution | `system/blockMeshDict` |
| Kinetic constants, conductivities, voltage list of the sweep | `constant/vrfbProperties` |

Inlet compositions, the OCV and the Darcy coefficients are computed automatically with `#eval`.

## Output

- `polarization.dat`: one line per voltage level with the columns V_work [V], I [A], i [mA/cm²], charge imbalance [mA/cm²], iterations,
  converged flag and time directory.
- One time directory per voltage level, holding the converged fields.
- `postProcessing/`: residuals, min/max of all concentrations, and the area-averaged inlet pressures (kinematic; multiply by ρ for Pa).

## Solver controls

Set in the `SIMPLE` sub-dictionary of `system/fvSolution`:

| Entry                | Default | Meaning |
|----------------------|---------|---------|
| `nFlowIter`          | 500     | Flow-only iterations before the electrochemistry starts |
| `flowUpdateInterval` | 50      | Flow update interval once the electrochemistry is active |
| `nChemIter`          | 1       | Electrochemistry iterations per solver iteration |
| `nPotCorr`           | 3       | Sub-iterations of the Butler–Volmer and potential equations |
| `convergence{}`      |         | `checkInterval`, `minIter`, `maxIter`, `resTol`, `currentTol`, `balanceTol`, `iAbsTol` |

## Status

Half-time stage (November 2026): the solver compiles and the base case is
set up. Planned next:

- Base-case runs and verification of the kinetics and source terms
- Mesh-independence study
- Comparison with He et al. (2023) at 273.15, 298.15 and 323.15 K
- Parametric studies (flow rate, inlet SOC, porosity) over temperature
- Proton flux across the membrane
- Post-processing scripts

## Reference

Q. He, Z. Li, D. Zhao, J. Yu, P. Tan, M. Guo, T. Liao, T. Zhao, M. Ni, "A 3D modelling study on all vanadium redox flow battery at various operating temperatures", *Energy* 282 (2023) 128934.
https://doi.org/10.1016/j.energy.2023.128934

## How to cite

R. T. Yakkala, S. Jayanti, "Development of vrfbFoam: an OpenFOAM Solver for Vanadium Redox Flow Battery (VRFB) Modeling", Indian Institute of Technology Madras, 2026.

## Licence
GPL-3.0 (derived from OpenFOAM's simpleFoam).

This offering is not approved or endorsed by OpenCFD Limited, producer and
distributor of the OpenFOAM software via www.openfoam.com, and owner of the
OPENFOAM® and OpenCFD® trade marks.

