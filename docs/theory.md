# Theory

The equations solved by `vrfbFoam`, with the file that implements each of them. The model follows He et al. [1].

## Assumptions

1. The domain is isothermal.
2. The flow is incompressible and laminar.
3. The cell operates in steady state; the inlet composition is constant.
4. Side reactions (hydrogen and oxygen evolution) are neglected.
5. The membrane passes ionic current only; no fluid or dissolved species cross it.

## Species

| Species | Symbol | Charge number | Half-cell | Field |
|---------|--------|---------------|-----------|-------|
| V²⁺ | $c_{II}$ | +2 | negative | `c_V2` |
| V³⁺ | $c_{III}$ | +3 | negative | `c_V3` |
| VO²⁺ | $c_{IV}$ | +2 | positive | `c_V4` |
| VO₂⁺ | $c_{V}$ | +1 | positive | `c_V5` |
| H⁺ | $c_{H^+}$ | +1 | both | `c_H` |
| SO₄²⁻ | $c_{SO_4^{2-}}$ | −2 | both | `c_SO4` |

Local state of charge (SOC):

```math
SOC_{neg} = \frac{c_{II}}{c_{II}+c_{III}}, \qquad SOC_{pos} = \frac{c_{V}}{c_{IV}+c_{V}}
```

## Fluid flow

`UEqn.H`, `pEqn.H`, `constant/fvOptions`

```math
\nabla\cdot\mathbf{u} = 0
```

```math
\nabla\cdot(\mathbf{u}\mathbf{u}) = -\nabla p + \nabla\cdot\left[\frac{\nu}{\varepsilon}\left(\nabla\mathbf{u}+(\nabla\mathbf{u})^T\right)\right] - \frac{\nu}{\kappa}\mathbf{u}
```

```math
\kappa = \frac{\varepsilon^3 d_f^2}{16\,k_{CK}(1-\varepsilon)^2}
```

- $\mathbf{u}$: superficial velocity [m/s]
- $p$: kinematic pressure, $p/\rho$ [m²/s²]
- $\nu$: kinematic viscosity [m²/s]
- $\varepsilon$: porosity, equal to 1 in the channels
- $\kappa$: permeability [m²]; the Darcy term acts only in the electrodes
- $d_f$: fibre diameter [m]
- $k_{CK}$: Carman–Kozeny constant

The Brinkman equation of [1] has a factor $1/\varepsilon^2$ on the convective term. It is not included here, because the viscous and Darcy terms dominate in the electrodes.

### Density and viscosity

`fluidPropertiesEqn.H`

```math
\rho_{neg} = -0.0006\,(T-T_{ref}) + 1.3686, \qquad \rho_{pos} = -0.0006\,(T-T_{ref}) + 1.3447
```

```math
\mu_{pos} = 4.5\,\rho_{pos}\exp\left[-0.06\,(T-T_0)+1.6\right]
```

```math
\mu_{neg} = 8\,\rho_{neg}\exp\left[-0.055\,(T-T_0)+1.4\right](1-SOC_{neg}) + \mu_{pos}\,SOC_{neg}
```

- $\rho$: density [g/ml]
- $\mu$: dynamic viscosity [mPa s]
- $T$: operating temperature [K]
- $T_{ref}$ = 298.15 K, $T_0$ = 273.15 K

## Species transport

`speciesTransportEqn.H`

```math
\nabla\cdot\left(-\frac{z_i F}{RT}D_i^{eff}c_i\nabla\phi_l + \mathbf{u}c_i - D_i^{eff}\nabla c_i\right) = S_i, \qquad D_i^{eff} = \varepsilon^{3/2}D_i
```

```math
\ln D_{II,III} = -\frac{2713.09}{T} - 5.67\left(1-0.14\,SOC-0.61\,SOC^2\right)
```

```math
\ln D_{IV,V} = -\frac{4122.59}{T} - 1.04\left(1+1.27\,SOC-5.87\,SOC^2\right)
```

- $z_i$: charge number
- $D_i$: diffusivity; the two correlations give cm²/s
- $F$ = 96485 C/mol, $R$ = 8.314 J/(mol K)
- $\phi_l$: ionic potential [V]
- $S_i$: molar source term [mol/(m³ s)]

| | V²⁺ | V³⁺ | VO²⁺ | VO₂⁺ | H⁺ | SO₄²⁻ |
|---|---|---|---|---|---|---|
| $S_i$ | $i_{neg}/F$ | $-i_{neg}/F$ | $i_{pos}/F$ | $-i_{pos}/F$ | $-2i_{pos}/F$ | 0 |

## Charge transport

`chargeTransportEqn.H`

```math
-\nabla\cdot\left(\sigma_l^{eff}\nabla\phi_l\right) = -i, \qquad -\nabla\cdot\left(\sigma_s^{eff}\nabla\phi_s\right) = i
```

```math
\sigma_l^{eff} = \varepsilon^{1.5}\sigma_l, \qquad \sigma_s^{eff} = (1-\varepsilon)^{1.5}\sigma_s
```

```math
\sigma_{l,pos} = \left[1.8\,(T-T_0)+93.503\right]SOC_{pos} + 4.6713\,(T-T_0)+172.07
```

```math
\sigma_{l,neg} = \left[0.705\,(T-T_0)+55.042\right]SOC_{neg} + 2.6176\,(T-T_0)+122.37
```

- $\phi_s$: electronic potential [V]
- $i$: volumetric current density, $i_{neg}$ or $i_{pos}$ [A/m³]
- $\sigma_s$: conductivity of the electrode material [S/m]
- $\sigma_l$: ionic conductivity; the two correlations give mS/cm

In the membrane, $\sigma_l^{eff}$ is the constant membrane conductivity $\sigma_m$.

## Electrochemical kinetics

`electrochemistryEqn.H`

Overpotential and equilibrium potentials:

```math
\eta = \phi_s-\phi_l-E_{eq}
```

```math
E_{eq,neg} = E^0_{neg}+\frac{RT}{F}\ln\frac{c_{III}}{c_{II}}, \qquad E_{eq,pos} = E^0_{pos}+\frac{RT}{F}\ln\left[\frac{c_V}{c_{IV}}\left(\frac{c_{H^+}}{c_{ref}}\right)^2\right]
```

- $\eta$: activation overpotential [V]
- $E^0$: standard potential [V]
- $c_{ref}$: reference proton concentration, 1000 mol/m³

The Butler–Volmer equation uses the concentrations at the fibre surface. A balance between reaction rate and mass transfer to the fibre eliminates these surface concentrations and gives the closed form used in the solver:

```math
i = i_0\,\frac{e_c-e_a}{1+A+B}, \qquad i_0 = aFk^0 c_R^{\alpha_c}c_O^{\alpha_a}, \qquad a = \frac{4(1-\varepsilon)}{d_f}
```

```math
e_a = \exp\left(\frac{\alpha_a F\eta}{RT}\right), \qquad e_c = \exp\left(-\frac{\alpha_c F\eta}{RT}\right)
```

```math
A = \frac{k^0}{k_m}c_R^{\alpha_c-1}c_O^{\alpha_a}e_a, \qquad B = \frac{k^0}{k_m}c_R^{\alpha_c}c_O^{\alpha_a-1}e_c
```

- $c_R$: reduced species, $c_{II}$ or $c_{IV}$ [mol/m³]
- $c_O$: oxidised species, $c_{III}$ or $c_{V}$ [mol/m³]
- $a$: specific surface area of the electrode [1/m]
- $k^0$: standard rate constant [m/s]
- $k_m$: local mass-transfer coefficient [m/s]
- $\alpha_a,\ \alpha_c$: charge-transfer coefficients

When $k_m\to\infty$, $A$ and $B$ vanish and the Butler–Volmer equation with bulk concentrations is recovered. For a large overpotential, $i$ tends to the limiting value $-aFk_mc_R$ (anodic) or $aFk_mc_O$ (cathodic).

### Temperature and velocity dependence

`readVRFBProperties.H`, `electrochemistryEqn.H`

```math
E^0 = E^0_{ref}+\frac{\Delta S}{F}(T-T_{ref}), \qquad k^0 = k^0_{ref}\exp\left[\frac{FE^0}{R}\left(\frac{1}{T_{ref}}-\frac{1}{T}\right)\right]
```

```math
k_m = 8.85\times10^{-4}\,|\mathbf{u}|^{0.9}
```

- $\Delta S$: entropy change, 21.7 J/(mol K) negative and 100 J/(mol K) positive

## Boundary conditions

| Boundary | Condition |
|----------|-----------|
| Inlets | Fixed flow rate and composition |
| Outlets | $p=0$, zero-gradient concentrations |
| `sides` | Symmetry |
| `negRib` | $\phi_s=0$ |
| `posRib`, potentiostatic | $\phi_s=V_{cell}$ |
| `posRib`, galvanostatic | $\partial\phi_s/\partial n=-f i_{app}/\sigma_s^{eff}$ |
| All others | Impermeable and electrically insulated |

- $i_{app}$: current density on the active area [A/m²]
- $f$: ratio of active area to rib area, `ribFactor` = 2

Inlet composition:

```math
c_{II}=c_V=SOC_{in}\,c_V^0, \qquad c_{III}=c_{IV}=(1-SOC_{in})\,c_V^0
```

```math
c_{H^+,neg}=4000+(SOC_{in}-0.5)\,c_V^0, \qquad c_{H^+,pos}=4000+(SOC_{in}+0.5)\,c_V^0
```

- $c_V^0$: total vanadium concentration, 1500 mol/m³

## References

1. Q. He et al., "A 3D modelling study on all vanadium redox flow battery at various operating temperatures", *Energy* 282 (2023) 128934. https://doi.org/10.1016/j.energy.2023.128934
