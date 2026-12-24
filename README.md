# vrfbFoam

**An OpenFOAM solver for vanadium redox flow battery (VRFB) modelling**

Ravi Teja Yakkala, Indian Institute of Technology Madras, India

`vrfbFoam` is a three-dimensional, steady-state, isothermal solver for an all-vanadium redox flow battery in discharge. It couples the flow in the channels and porous electrodes with species transport, charge conservation and electrochemical kinetics, over a wide range of operating temperatures. It is derived from `simpleFoam`, written for OpenFOAM v2412, and based on the model of He et al. [1].

<img src="figures/validation_potentiostatic.png" width="520" alt="Polarisation curve from vrfbFoam compared with He et al.">

*Polarisation curve at 293.15 K, SOC 0.5 and 30 ml/min, compared with the simulations of He et al. (reference [15] in the legend).*

## Contents

1. [Background](#1-background)
2. [Theory](#2-theory)
3. [Implementation](#3-implementation)
4. [Installation](#4-installation)
5. [The unit-cell case](#5-the-unit-cell-case)
6. [Running the case](#6-running-the-case)
7. [Results](#7-results)
8. [Conclusions and future work](#8-conclusions-and-future-work)
9. [References](#references)

## 1. Background

Wind and solar power fluctuate, so their growing share of electricity production needs large-scale, long-duration energy storage. Redox flow batteries suit this scale, and the all-vanadium battery is the most prominent type.

Temperature strongly affects a VRFB. It changes the electrolyte properties, the reaction rates and the flow in the porous electrodes, and a battery next to a wind or solar plant sees a wide range of ambient temperatures. OpenFOAM has no dedicated VRFB solver; `vrfbFoam` was developed to fill that gap with an open model that can be extended and run in parallel without licence limits.

### Working principle

<img src="figures/working_principle.png" width="640" alt="Working principle of a VRFB during discharge">

Two electrolytes are pumped from their tanks through porous carbon-felt electrodes, separated by an ion-exchange membrane. During discharge:

- Negative electrode: V²⁺ → V³⁺ + e⁻
- Positive electrode: VO₂⁺ + 2H⁺ + e⁻ → VO²⁺ + H₂O

Electrons travel through the external circuit, and protons cross the membrane to close it.

### Modes of operation

| Mode | Imposed on the positive rib | Result | Best for |
|------|-----------------------------|--------|----------|
| Potentiostatic | Cell voltage (Dirichlet) | Current density | Polarisation curves; more stable and faster |
| Galvanostatic | Current density (Neumann) | Cell voltage | Comparison with constant-current experiments |

Both modes solve the same equations.

## 2. Theory

### Assumptions

1. The domain is isothermal.
2. The flow is incompressible and laminar.
3. The battery operates in steady state, with constant inlet composition.
4. Side reactions, such as hydrogen and oxygen evolution, are neglected.
5. Apart from protons, the membrane allows no mass or ion transport.

### Species

| Species | Symbol | Charge number | Half-cell | Field |
|---------|--------|---------------|-----------|-------|
| V²⁺ | $c_{II}$ | +2 | negative | `c_V2` |
| V³⁺ | $c_{III}$ | +3 | negative | `c_V3` |
| VO²⁺ | $c_{IV}$ | +2 | positive | `c_V4` |
| VO₂⁺ | $c_{V}$ | +1 | positive | `c_V5` |
| H⁺ | $c_{H}$ | +1 | both | `c_H` |
| SO₄²⁻ | $c_{SO_4}$ | −2 | both | `c_SO4` |

```math
SOC_{neg} = \frac{c_{II}}{c_{II}+c_{III}}, \qquad SOC_{pos} = \frac{c_{V}}{c_{IV}+c_{V}}
```

- $SOC$: local state of charge

### Fluid flow

Navier–Stokes in the channels and Brinkman in the electrodes, as solved in `UEqn.H` and `pEqn.H`:

```math
\nabla\cdot\mathbf{u} = 0
```

```math
\nabla\cdot(\mathbf{u}\mathbf{u}) = -\nabla p + \nabla\cdot\left[\frac{\nu}{\varepsilon}\left(\nabla\mathbf{u}+(\nabla\mathbf{u})^T\right)\right] - \frac{\nu}{\kappa}\mathbf{u}, \qquad \kappa = \frac{\varepsilon^3 d_f^2}{16\,k_{CK}(1-\varepsilon)^2}
```

- $\mathbf{u}$: superficial velocity [m/s]
- $p$: kinematic pressure [m²/s²]
- $\nu$: kinematic viscosity [m²/s]
- $\varepsilon$: porosity (1 in the channels)
- $\kappa$: permeability [m²]; the Darcy term acts in the electrodes only
- $d_f$: fibre diameter [m]
- $k_{CK}$: Carman–Kozeny constant

The factor $1/\varepsilon^2$ on the convective term of the Brinkman equation is not included; the viscous and Darcy terms dominate in the electrodes.

Density and viscosity [2, 3]:

```math
\rho_{neg} = -0.0006\,(T-T_{ref})+1.3686, \qquad \rho_{pos} = -0.0006\,(T-T_{ref})+1.3447
```

```math
\mu_{pos} = 4.5\,\rho_{pos}\exp\left[-0.06\,(T-T_0)+1.6\right]
```

```math
\mu_{neg} = 8\,\rho_{neg}\exp\left[-0.055\,(T-T_0)+1.4\right](1-SOC_{neg})+\mu_{pos}\,SOC_{neg}
```

- $\rho$: density [g/ml]
- $\mu$: dynamic viscosity [mPa s]
- $T$: operating temperature [K]
- $T_{ref}$ = 298.15 K, $T_0$ = 273.15 K

### Species transport

Nernst–Planck equation with migration, convection and diffusion:

```math
\nabla\cdot\left(-\frac{z_iF}{RT}D_i^{eff}c_i\nabla\phi_l+\mathbf{u}c_i-D_i^{eff}\nabla c_i\right) = S_i, \qquad D_i^{eff} = \varepsilon^{3/2}D_i
```

```math
\ln D_{II,III} = -\frac{2713.09}{T}-5.67\left(1-0.14\,SOC-0.61\,SOC^2\right)
```

```math
\ln D_{IV,V} = -\frac{4122.59}{T}-1.04\left(1+1.27\,SOC-5.87\,SOC^2\right)
```

- $z_i$: charge number
- $D_i$: diffusivity; the correlations [2] give cm²/s
- $\phi_l$: ionic potential [V]
- $F$ = 96485 C/mol, $R$ = 8.314 J/(mol K)
- $S_i$: source term [mol/(m³ s)], from the table below

| | V²⁺ | V³⁺ | VO²⁺ | VO₂⁺ | H⁺ | SO₄²⁻ |
|---|---|---|---|---|---|---|
| $S_i$ | $i_{neg}/F$ | $-i_{neg}/F$ | $i_{pos}/F$ | $-i_{pos}/F$ | $-2i_{pos}/F$ | 0 |

### Charge transport

```math
-\nabla\cdot\left(\sigma_l^{eff}\nabla\phi_l\right) = -i, \qquad -\nabla\cdot\left(\sigma_s^{eff}\nabla\phi_s\right) = i
```

```math
\sigma_l^{eff} = \varepsilon^{1.5}\sigma_l, \qquad \sigma_s^{eff} = (1-\varepsilon)^{1.5}\sigma_s
```

```math
\sigma_{l,pos} = \left[1.8\,(T-T_0)+93.503\right]SOC_{pos}+4.6713\,(T-T_0)+172.07
```

```math
\sigma_{l,neg} = \left[0.705\,(T-T_0)+55.042\right]SOC_{neg}+2.6176\,(T-T_0)+122.37
```

- $\phi_s$: electronic potential [V]
- $i$: volumetric current density, $i_{neg}$ or $i_{pos}$ [A/m³]
- $\sigma_s$: conductivity of the electrode material [S/m]
- $\sigma_l$: ionic conductivity; the correlations [4] give mS/cm

In the membrane, only the ionic potential is solved, with the constant conductivity $\sigma_m$.

### Electrochemical kinetics

```math
\eta = \phi_s-\phi_l-E_{eq}
```

```math
E_{eq,neg} = E^0_{neg}+\frac{RT}{F}\ln\frac{c_{III}}{c_{II}}, \qquad E_{eq,pos} = E^0_{pos}+\frac{RT}{F}\ln\left[\frac{c_V}{c_{IV}}\left(\frac{c_H}{c_{ref}}\right)^2\right]
```

- $\eta$: activation overpotential [V]
- $E_{eq}$: equilibrium potential [V]
- $E^0$: standard potential [V]
- $c_{ref}$: reference proton concentration, 1000 mol/m³

The reaction takes place at the fibre surface, where the concentrations differ from the bulk. Balancing the reaction rate with the mass transfer to the fibre eliminates the surface concentrations and gives a closed form of the Butler–Volmer equation:

```math
i = i_0\,\frac{e_c-e_a}{1+A+B}, \qquad i_0 = aFk^0c_R^{\alpha_c}c_O^{\alpha_a}, \qquad a = \frac{4(1-\varepsilon)}{d_f}
```

```math
e_a = \exp\left(\frac{\alpha_aF\eta}{RT}\right), \qquad e_c = \exp\left(-\frac{\alpha_cF\eta}{RT}\right)
```

```math
A = \frac{k^0}{k_m}c_R^{\alpha_c-1}c_O^{\alpha_a}e_a, \qquad B = \frac{k^0}{k_m}c_R^{\alpha_c}c_O^{\alpha_a-1}e_c
```

- $c_R$: reduced species, $c_{II}$ or $c_{IV}$ [mol/m³]
- $c_O$: oxidised species, $c_{III}$ or $c_V$ [mol/m³]
- $a$: specific surface area [1/m]
- $k^0$: standard rate constant [m/s]
- $k_m$: local mass-transfer coefficient [m/s]
- $\alpha_a$ and $\alpha_c$: charge-transfer coefficients, both 0.5

The factor $1/(1+A+B)$ is the mass-transfer limitation. It tends to 1 for fast mass transfer. At large overpotentials, the current tends to the limiting values $-aFk_mc_R$ (anodic) and $aFk_mc_O$ (cathodic).

Temperature and velocity dependence:

```math
E^0 = E^0_{ref}+\frac{\Delta S}{F}(T-T_{ref}), \qquad k^0 = k^0_{ref}\exp\left[\frac{FE^0}{R}\left(\frac{1}{T_{ref}}-\frac{1}{T}\right)\right], \qquad k_m = 8.85\times10^{-4}\,|\mathbf{u}|^{0.9}
```

- $\Delta S$: entropy change of the half-cell reaction [J/(mol K)]

### Model parameters

| Parameter | Negative | Positive |
|-----------|---------:|---------:|
| Standard potential at 298.15 K [V] | −0.255 | 1.004 |
| Rate constant at 298.15 K [m/s] | 1.7 × 10⁻⁷ | 6.8 × 10⁻⁷ |
| Entropy change [J/(mol K)] | 21.7 | 100 |

| Parameter | Value |
|-----------|------:|
| H⁺ diffusivity | 9.3 × 10⁻⁹ m²/s |
| SO₄²⁻ diffusivity | 1.1 × 10⁻⁹ m²/s |
| Electrode material conductivity | 5000 S/m |
| Membrane conductivity | 12 S/m |

## 3. Implementation

| File | Content |
|------|---------|
| `vrfbFoam.C` | Main program: staged loop, cell current, polarisation sweep |
| `createFields.H` | Fields, zone masks, porosity and membrane helpers |
| `readVRFBProperties.H` | Run-time constants, E⁰(T) and k⁰(T) |
| `fluidPropertiesEqn.H` | Electrolyte density and viscosity |
| `UEqn.H`, `pEqn.H` | Momentum and pressure (SIMPLE) |
| `electrochemistryEqn.H` | Nernst potentials, overpotentials, Butler–Volmer |
| `chargeTransportEqn.H` | Ionic and electronic potentials |
| `speciesTransportEqn.H` | Nernst–Planck equations of the six species |

### Solution algorithm

<img src="figures/algorithm.png" width="560" alt="Solution algorithm of vrfbFoam">

1. The first `nFlowIter` iterations solve the flow only.
2. The electrochemistry is then switched on. The flow is updated every `flowUpdateInterval` iterations, because the viscosity depends on the SOC.
3. In each iteration, the Butler–Volmer and potential equations are sub-iterated `nPotCorr` times before the species equations are solved once.
4. Convergence is checked every `checkInterval` iterations. The converged result is written to `polarization.dat`, and the next voltage in the list, if any, is applied.

### Five regions on one mesh

The cell is a single mesh with five cellZones: `negChannel`, `negElectrode`, `membrane`, `posElectrode` and `posChannel`. Masks that are 1 inside a zone and 0 outside restrict each property and source to its region.

The membrane is made impermeable in three ways: a large Darcy coefficient stops the flow, a face mask (`openFace`) removes the diffusion and migration fluxes, and a constraint in `fvOptions` keeps the concentrations at zero.

### Linearised reaction source

The current depends exponentially on the potentials, so the source is linearised with a Newton step:

```math
g = i_0\frac{F}{RT}\,\frac{\alpha_ae_a+\alpha_ce_c}{1+A+B}
```

```math
-\nabla\cdot\left(\sigma_l^{eff}\nabla\phi_l\right)+g\,\phi_l = -i^*+g\,\phi_l^*
```

```math
-\nabla\cdot\left(\sigma_s^{eff}\nabla\phi_s\right)+g\,\phi_s = i^*+g\,\phi_s^*+g\,(\phi_l-\phi_l^*)
```

- $g$: linearisation coefficient, $-\partial i/\partial\eta$ at constant $A$ and $B$ [A/(m³ V)]
- Superscript *: value of the previous sub-iteration

The terms in $g$ cancel at convergence, which recovers the original equations.

## 4. Installation

Requires OpenFOAM v2412 ([openfoam.com](https://www.openfoam.com)). With the OpenFOAM environment loaded:

```bash
git clone https://github.com/ravitejayakkala/vrfbFoam.git
cd vrfbFoam/vrfbFoam
wmake
```

The executable is placed in `$FOAM_USER_APPBIN`.

## 5. The unit-cell case

`vrfbUnitCell` is one segment of an interdigitated flow field. The electrolyte is forced from the inflow channel, through the electrode under the rib, to the outflow channel.

<img src="figures/unit_cell.png" width="460" alt="Cross-section of the unit cell">

<img src="figures/unit_cell_top_view.png" width="600" alt="Top view of the negative channel layer">

| Parameter | Base case |
|-----------|-----------|
| Active area | 2 mm × 16 mm |
| Electrode / membrane thickness | 1 mm / 50 µm |
| Rib width; channel width and depth | 1 mm |
| Porosity / fibre diameter | 0.9 / 10 µm |
| Carman–Kozeny constant | 4.28 |
| Temperature | 293.15 K |
| Inlet SOC / total vanadium | 0.5 / 1.5 M |
| Total flow rate | 30 ml/min over 5 inflow channels |
| Mesh | 236 800 hexahedral cells |

### Case structure

```
vrfbUnitCell/
├── 0.orig/                  U p eps phi_l phi_s c_V2 c_V3 c_V4 c_V5 c_H c_SO4
├── constant/
│   ├── operatingConditions  mode, voltage or current, T, SOC, flow rate
│   ├── electrodeParameters  porosity, fibre diameter, conductivity
│   ├── vrfbProperties       model constants, voltage list
│   ├── fvOptions            Darcy terms, membrane constraints
│   ├── transportProperties
│   └── turbulenceProperties
├── system/                  blockMeshDict controlDict fvSchemes fvSolution
│                            setFieldsDict decomposeParDict
├── Allrun
└── Allclean
```

The inlet composition, open-circuit voltage (OCV) and Darcy coefficients are computed in the dictionaries with `#eval`. No parameter change needs recompilation.

### Boundary conditions

<img src="figures/boundary_patches.png" width="520" alt="Boundary patches and cellZones">

| Patch | Flow | Electronic potential | Species |
|-------|------|----------------------|---------|
| `negInlet`, `posInlet` | `flowRateInletVelocity` | zero gradient | fixed inlet composition |
| `negOutlet`, `posOutlet` | p = 0, `inletOutlet` | zero gradient | zero gradient |
| `negRib` | no slip | 0 V | zero gradient |
| `posRib` | no slip | voltage or gradient, by mode | zero gradient |
| `walls` | no slip | zero gradient | zero gradient |
| `sides` | symmetry | symmetry | symmetry |

In galvanostatic mode, the gradient at `posRib` is

```math
\frac{\partial\phi_s}{\partial n} = -\frac{10\,i_{app}\,f_{rib}}{(1-\varepsilon_{pos})^{1.5}\sigma_s}
```

- $i_{app}$: applied current density, `iApp` [mA/cm²]
- $f_{rib}$: active area divided by rib area, `ribFactor` = 2

### Solver controls

In the `SIMPLE` dictionary of `system/fvSolution`:

| Entry | Value | Meaning |
|-------|------:|---------|
| `nFlowIter` | 500 | Flow-only iterations before the electrochemistry |
| `flowUpdateInterval` | 50 | Iterations between flow updates (0: frozen flow) |
| `nChemIter` | 1 | Electrochemistry iterations per solver iteration |
| `nPotCorr` | 3 | Sub-iterations of Butler–Volmer and potentials |
| `checkInterval` | 10 | Iterations between convergence checks |
| `minIter`, `maxIter` | 50, 50000 | Limits per voltage level |
| `resTol` | 10⁻⁶ | Largest initial residual of potentials and species |
| `currentTol` | 10⁻⁵ | Relative change of current density between checks |
| `balanceTol` | 10⁻³ | Relative charge imbalance |
| `iAbsTol` | 10⁻³ | Absolute floor of the two current criteria [mA/cm²] |

The last seven entries are in the `convergence` sub-dictionary.

## 6. Running the case

From the top folder of the repository:

```bash
mkdir -p $FOAM_RUN
cp -r vrfbUnitCell $FOAM_RUN/
cd $FOAM_RUN/vrfbUnitCell
./Allrun
```

`Allrun` runs on eight cores; change `numberOfSubdomains` in `system/decomposeParDict` for another number. To run in serial:

```bash
cp -r 0.orig 0
blockMesh > log.blockMesh
checkMesh > log.checkMesh
setFields > log.setFields
vrfbFoam > log.vrfbFoam 2>&1
```

### Choosing the mode

As supplied, the case is galvanostatic at 60 mA/cm².

| Run | `constant/operatingConditions` | `constant/vrfbProperties` |
|-----|--------------------------------|---------------------------|
| One current density | `mode galvanostatic;` and `iApp` | leave `voltages ();` |
| One voltage | `mode potentiostatic;` and `Vcell` | leave `voltages ();` |
| Polarisation curve | `mode potentiostatic;` and `Vcell` for the first voltage | list the next voltages after `#else` |

For example, `Vcell 1.2;` with `voltages (0.8 0.5);` solves 1.2, 0.8 and 0.5 V in one run. Each voltage starts from the converged solution of the one before. Keep the list empty in galvanostatic mode.

### Output

- `polarization.dat`: one line per voltage level, with voltage [V], current [A], current density [mA/cm²], charge imbalance [mA/cm²], iterations, convergence flag and time directory. The file may stay empty until the run ends; the log shows the current values.
- Time directories: the converged fields of each level.
- `postProcessing/`: residuals, concentration bounds, inlet pressures (kinematic; multiply by density for Pa) and cell voltage.

## 7. Results

### Grid independence

293.15 K, SOC 0.5, 20 ml/min.

| Cells | Pressure drop, negative [m²/s²] | Pressure drop, positive [m²/s²] | Current density [mA/cm²] |
|------:|------:|------:|------:|
| 236 800 | 0.5641 | 0.4331 | 502.5048 |
| 473 600 | 0.5654 | 0.4345 | 502.1461 |
| 947 200 | 0.5669 | 0.4352 | 502.0706 |
| 1 894 400 | 0.5691 | 0.4369 | 502.0778 |

The current density differs by 0.085 % between the coarsest and finest mesh, so the 236 800-cell mesh is used.

### Validation

**Potentiostatic mode:** the polarisation curve at the top of this page agrees well with the simulations of He et al. [1].

**Galvanostatic mode:** cell voltage against SOC at 60 mA/cm², 20 ml/min and 293.15 K, compared with the experiments of Yin et al. [2] (reference [25] in the legend).

<img src="figures/validation_galvanostatic.png" width="520" alt="Cell voltage against SOC compared with Yin et al.">

**Comparison of the modes** at 293.15 K, SOC 0.5 and 30 ml/min:

| Mode | Imposed | Result | Iterations |
|------|---------|--------|-----------:|
| Galvanostatic | 60 mA/cm² | 1.271 V | 10 180 |
| Potentiostatic | 1.271 V | 59.857 mA/cm² | 1 710 |

<img src="figures/mode_comparison_ipos.png" width="680" alt="Volumetric current density in the positive electrode for both modes">

*Volumetric current density in the positive electrode, plane x = 8 mm.*

Both modes give the same distribution. The reaction is fastest near the membrane and slowest below the channels. The potentiostatic mode converges about six times faster, so it is used for the studies below.

### Effect of temperature

SOC 0.5, 30 ml/min.

<img src="figures/effect_temperature.png" width="520" alt="Polarisation curves at three temperatures">

Performance improves with temperature. At 323.15 K the reactants are consumed faster, and the curve bends at high current density as concentration losses take over.

Positive half-cell at 0.8 V, plane x = 8 mm. Left to right: 273.15, 293.15 and 323.15 K.

| Quantity | Distribution |
|----------|--------------|
| Local current density | <img src="figures/contour_current_density.png" width="600" alt="Local current density"> |
| Velocity | <img src="figures/contour_velocity.png" width="600" alt="Velocity"> |
| VO₂⁺, bulk | <img src="figures/contour_cV5_bulk.png" width="600" alt="Bulk concentration"> |
| VO₂⁺, fibre surface | <img src="figures/contour_cV5_surface.png" width="600" alt="Surface concentration"> |

The local current density rises with temperature and is highest at the rib edges. The velocity field hardly changes. The surface concentration is much lower than the bulk concentration at 323.15 K.

### Effect of flow rate and SOC

293.15 K. Left: three flow rates at SOC 0.5. Right: three SOC values at 30 ml/min.

<img src="figures/effect_flow_rate.png" width="410" alt="Effect of flow rate"> <img src="figures/effect_soc.png" width="410" alt="Effect of SOC">

A higher flow rate increases the mass-transfer coefficient and the current density; at 10 ml/min the cell is starved of reactant. A higher SOC raises the surface concentration and reduces the concentration overpotential.

## 8. Conclusions and future work

- The 236 800-cell mesh is grid-independent to within 0.085 % in current density.
- The solver agrees well with published experiments in galvanostatic mode and published simulations in potentiostatic mode.
- Raising the temperature from 273.15 K to 323.15 K markedly improves performance, through faster kinetics and higher ionic conductivity.
- Raising the flow rate or the inlet SOC reduces concentration losses and extends the polarisation curve.

Planned extensions are non-isothermal energy transport for stack-level thermal management, and transient charge–discharge cycling.

## References

1. Q. He, Z. Li, D. Zhao, J. Yu, P. Tan, M. Guo, T. Liao, T. Zhao, M. Ni, "A 3D modelling study on all vanadium redox flow battery at various operating temperatures", *Energy* 282 (2023) 128934.
2. S. Yin, L. Zhou, X. Du, Y. Yang, "Influence of temperature on performance of all vanadium redox flow battery: analysis of ionic mass transfer", *Ionics* 25 (2019) 593–606.
3. S. Ressel et al., "State of charge monitoring of vanadium redox flow batteries using half cell potentials and electrolyte density", *Journal of Power Sources* 378 (2018) 776–783.
4. S. Corcuera, M. Skyllas-Kazacos, "State-of-charge monitoring and electrolyte rebalancing methods for the vanadium redox flow battery", *European Chemical Bulletin* 1 (2012) 511–519.

## Citation

R. T. Yakkala, "vrfbFoam: an OpenFOAM solver for vanadium redox flow battery (VRFB) modeling", Indian Institute of Technology Madras, 2026.

## Licence

GNU General Public License v3 or later; see [LICENSE](LICENSE). `vrfbFoam` is derived from OpenFOAM's `simpleFoam`.

The schematic figures were prepared with the help of Google Gemini.

This offering is not approved or endorsed by OpenCFD Limited, producer and distributor of the OpenFOAM software via www.openfoam.com, and owner of the OPENFOAM® and OpenCFD® trade marks.
