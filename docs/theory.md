# Theory

This page summarizes the electrochemical model solved by `vrfbFoam`. 

## Contents

1. [Working principle](#1-working-principle)
2. [Computational domain and assumptions](#2-computational-domain-and-assumptions)
3. [Fluid flow](#3-fluid-flow)
4. [Species transport](#4-species-transport)
5. [Charge transport](#5-charge-transport)
6. [Electrochemical kinetics](#6-electrochemical-kinetics)
7. [Temperature dependence of the kinetic parameters](#7-temperature-dependence-of-the-kinetic-parameters)
8. [Boundary conditions](#8-boundary-conditions)
9. [References](#references)

## 1. Working principle

<img src="../figures/working_principle.png" width="640" alt="Working principle of a VRFB during discharge">

The negative and positive electrolytes are pumped from their tanks through porous carbon-felt electrodes, which are separated by an ion-exchange membrane. During discharge, V²⁺ is oxidized in the negative electrode and VO₂⁺ is reduced in the positive electrode:

- Negative electrode: V²⁺ → V³⁺ + e⁻
- Positive electrode: VO₂⁺ + 2H⁺ + e⁻ → VO²⁺ + H₂O

The electrons travel through the external circuit from the negative to the positive electrode. Proton transport through the membrane closes the circuit.

| Species | Notation | Charge number | Half-cell | Field |
|---------|----------|---------------|-----------|-------|
| V²⁺ | $c_{II}$ | +2 | negative | `c_V2` |
| V³⁺ | $c_{III}$ | +3 | negative | `c_V3` |
| VO²⁺ | $c_{IV}$ | +2 | positive | `c_V4` |
| VO₂⁺ | $c_{V}$ | +1 | positive | `c_V5` |
| H⁺ | $c_{H}$ | +1 | both | `c_H` |
| SO₄²⁻ | $c_{SO_4}$ | −2 | both | `c_SO4` |

The local state of charge of the two electrolytes is

```math
SOC_{neg} = \frac{c_{II}}{c_{II}+c_{III}}, \qquad SOC_{pos} = \frac{c_{V}}{c_{IV}+c_{V}}
```

- $SOC$: state of charge [-]
- $c_i$: concentration of species $i$ [mol/m³]

## 2. Computational domain and assumptions

The domain is a unit cell of a battery with interdigitated flow fields on both sides. The inlet and outlet channels are separated, which forces the electrolyte through the porous electrode beneath the ribs. The flow-field configuration of He et al. [12] is adopted so that the model can be validated against their results.

The unit cell has a 2 mm × 16 mm active area. On each side it contains half an inflow channel and half an outflow channel, with symmetry planes through the channel centre lines.

<img src="../figures/unit_cell.png" width="460" alt="Cross-section of the unit cell">

*Cross-section in the yz-plane (membrane not to scale).*

<img src="../figures/unit_cell_top_view.png" width="600" alt="Top view of the negative channel layer">

*Top view of the negative channel layer (xy-plane).*

Assumptions:

1. The whole domain is isothermal, because of the good thermal conductivity and high heat capacity of the liquid electrolyte.
2. The flow is incompressible and laminar.
3. The battery operates in steady state, since the external tanks are large enough for the inlet composition to be constant.
4. Side reactions, such as hydrogen and oxygen evolution, are neglected.
5. Apart from protons, the membrane does not allow any mass or ion transport.

Geometric and operating parameters of the base case [12]:

| Parameter | Symbol | Value | Range |
|-----------|--------|-------|-------|
| Electrode thickness | $t_e$ | 1 mm | 0.5–1.5 mm |
| Membrane thickness | $t_m$ | 50 µm | |
| Rib width | $w_{rib}$ | 1 mm | |
| Channel width / depth / length | $w_c$ / $h_c$ / $L$ | 1 mm / 1 mm / 16 mm | |
| Number of inflow channels | $n_c$ | 5 | |
| Electrode porosity | $\varepsilon$ | 0.9 | 0.8–0.93 |
| Fibre diameter | $d_f$ | 10 µm | 5–20 µm |
| Carman–Kozeny constant | $k_{CK}$ | 4.28 | |
| Inlet state of charge | $SOC_{in}$ | 0.5 | 0.2–0.8 |
| Total inlet flow rate | $Q_{in}$ | 30 ml/min | 10–60 ml/min |
| Total vanadium concentration | $c_V^0$ | 1.5 M | |
| Working voltage | $V_{work}$ | OCV to 0.15 V | |
| Operating temperature | $T$ | 293.15 K (tutorial case) | 273.15–323.15 K |

## 3. Fluid flow

*Implemented in `UEqn.H`, `pEqn.H`, `fluidPropertiesEqn.H` and `constant/fvOptions`.*

The electrolyte flow is described by the continuity equation, with the Navier–Stokes equations in the channels and the Brinkman equations in the porous electrodes [1, 2]:

```math
\nabla\cdot\mathbf{u} = 0
```

Channels:

```math
\rho(\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p + \nabla\cdot\left[\mu\left(\nabla\mathbf{u}+(\nabla\mathbf{u})^T\right)\right]
```

Electrodes:

```math
\frac{\rho}{\varepsilon^2}(\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p + \nabla\cdot\left[\frac{\mu}{\varepsilon}\left(\nabla\mathbf{u}+(\nabla\mathbf{u})^T\right)\right] - \frac{\mu}{\kappa}\mathbf{u}
```

- $\mathbf{u}$: superficial velocity [m/s]
- $p$: pressure [Pa]
- $\rho$: density [kg/m³]
- $\mu$: dynamic viscosity [Pa s]
- $\varepsilon$: porosity [-]
- $\kappa$: permeability [m²]

The solver divides these equations by $\rho$, so its field `p` is the kinematic pressure $p/\rho$ [m²/s²]. It also leaves out the factor $1/\varepsilon^2$ on the convective term, because the viscous and Darcy terms dominate in the electrodes.

The permeability follows the Carman–Kozeny equation [3]:

```math
\kappa = \frac{\varepsilon^3 d_f^2}{16\,k_{CK}(1-\varepsilon)^2}
```

- $d_f$: fibre diameter [m]
- $k_{CK}$: Carman–Kozeny constant [-]

The density and viscosity of both electrolytes depend on temperature. The viscosity of the negative electrolyte also depends on its state of charge [4, 5]:

```math
\rho_{neg} = -0.0006\,(T-T_{ref})+1.3686, \qquad \rho_{pos} = -0.0006\,(T-T_{ref})+1.3447
```

```math
\mu_{pos} = 4.5\,\rho_{pos}\exp\left[-0.06\,(T-T_0)+1.6\right]
```

```math
\mu_{neg} = 8\,\rho_{neg}\exp\left[-0.055\,(T-T_0)+1.4\right](1-SOC_{neg})+\mu_{pos}\,SOC_{neg}
```

- $\rho$: density, here in g/ml
- $\mu$: dynamic viscosity, here in mPa s
- $T$: operating temperature [K]
- $T_{ref}$ = 298.15 K, $T_0$ = 273.15 K

The specific surface area of the fibrous electrode is [6]

```math
a = \frac{4(1-\varepsilon)}{d_f}
```

- $a$: specific surface area [1/m]

## 4. Species transport

*Implemented in `speciesTransportEqn.H`.*

The transport of the dissolved species is described by the Nernst–Planck equation, with migration, convection and diffusion [7]:

```math
\mathbf{N}_i = -\frac{z_i c_i D_i^{eff}}{RT}F\nabla\phi_l+\mathbf{u}c_i-D_i^{eff}\nabla c_i, \qquad \nabla\cdot\mathbf{N}_i = S_i
```

- $\mathbf{N}_i$: molar flux of species $i$ [mol/(m² s)]
- $z_i$: charge number [-]
- $D_i^{eff}$: effective diffusivity [m²/s]
- $\phi_l$: ionic potential [V]
- $F$ = 96485 C/mol, $R$ = 8.314 J/(mol K)
- $S_i$: source term [mol/(m³ s)]

The effective diffusivity in the porous electrode follows the Bruggeman correction [8]:

```math
D_i^{eff} = \varepsilon^{3/2}D_i
```

The diffusivities of the vanadium species depend on temperature and on the SOC [4]:

```math
\ln D_{II,III} = -\frac{2713.09}{T}-5.67\left(1-0.14\,SOC-0.61\,SOC^2\right)
```

```math
\ln D_{IV,V} = -\frac{4122.59}{T}-1.04\left(1+1.27\,SOC-5.87\,SOC^2\right)
```

- $D_i$: diffusivity, here in cm²/s

Constant values are used for H⁺ and SO₄²⁻ (see the [parameter table](#model-parameters)).

The source terms are related to the volumetric transfer current densities:

```math
S_{II} = \frac{i_{neg}}{F}, \quad S_{III} = -\frac{i_{neg}}{F}, \quad S_{IV} = \frac{i_{pos}}{F}, \quad S_{V} = -\frac{i_{pos}}{F}, \quad S_{H} = -\frac{2i_{pos}}{F}, \quad S_{SO_4} = 0
```

- $i_{neg}$ and $i_{pos}$: volumetric transfer current densities [A/m³], with the sign convention of [Section 6](#6-electrochemical-kinetics)

## 5. Charge transport

*Implemented in `chargeTransportEqn.H`.*

Charge is conserved in the electrolyte (ionic potential) and in the solid fibres (electronic potential) of each electrode:

```math
\nabla\cdot\mathbf{i}_l = -\nabla\cdot\left(\sigma_l^{eff}\nabla\phi_l\right) = -i_k
```

```math
\nabla\cdot\mathbf{i}_s = -\nabla\cdot\left(\sigma_s^{eff}\nabla\phi_s\right) = i_k
```

- $k$: electrode, neg or pos
- $\mathbf{i}_l$ and $\mathbf{i}_s$: ionic and electronic current densities [A/m²]
- $\phi_s$: electronic potential [V]

The conductivities use the Bruggeman correction:

```math
\sigma_l^{eff} = \varepsilon^{1.5}\sigma_l, \qquad \sigma_s^{eff} = (1-\varepsilon)^{1.5}\sigma_s
```

- $\sigma_l$: ionic conductivity of the electrolyte
- $\sigma_s$: conductivity of the electrode material [S/m]

The ionic conductivity of the electrolytes depends on temperature and SOC [9]:

```math
\sigma_{l,pos} = \left[1.8\,(T-T_0)+93.503\right]SOC_{pos}+4.6713\,(T-T_0)+172.07
```

```math
\sigma_{l,neg} = \left[0.705\,(T-T_0)+55.042\right]SOC_{neg}+2.6176\,(T-T_0)+122.37
```

- $\sigma_{l,pos}$ and $\sigma_{l,neg}$: here in mS/cm

In the membrane, only the ionic potential is defined, and Ohm's law is applied with the membrane conductivity $\sigma_m$. No reaction takes place there.

## 6. Electrochemical kinetics

*Implemented in `electrochemistryEqn.H`.*

### Overpotential and equilibrium potentials

The activation overpotential of electrode $k$ is

```math
\eta_k = \phi_s-\phi_l-E_{eq,k}
```

The equilibrium potentials follow from the Nernst equation [10]:

```math
E_{eq,neg} = E^0_{neg}+\frac{RT}{F}\ln\left(\frac{c_{III}}{c_{II}}\right), \qquad E_{eq,pos} = E^0_{pos}+\frac{RT}{F}\ln\left[\frac{c_V}{c_{IV}}\left(\frac{c_H}{c_{ref}}\right)^2\right]
```

- $\eta_k$: activation overpotential [V]
- $E_{eq,k}$: equilibrium potential [V]
- $E^0_k$: standard potential [V]
- $c_{ref}$: reference concentration, 1000 mol/m³

### Butler–Volmer equation with surface concentrations

The reaction takes place at the fibre surface, where the concentrations differ from the bulk. The Butler–Volmer equations are [11]

```math
i_{neg} = aFk^0_{neg}\,c_{II}^{\alpha_c}c_{III}^{\alpha_a}\left[\frac{c^s_{III}}{c_{III}}\exp\left(-\frac{\alpha_cF\eta_{neg}}{RT}\right)-\frac{c^s_{II}}{c_{II}}\exp\left(\frac{\alpha_aF\eta_{neg}}{RT}\right)\right]
```

```math
i_{pos} = aFk^0_{pos}\,c_{IV}^{\alpha_c}c_{V}^{\alpha_a}\left[\frac{c^s_{V}}{c_{V}}\exp\left(-\frac{\alpha_cF\eta_{pos}}{RT}\right)-\frac{c^s_{IV}}{c_{IV}}\exp\left(\frac{\alpha_aF\eta_{pos}}{RT}\right)\right]
```

- $c^s_i$: concentration at the fibre surface [mol/m³]
- $k^0_k$: standard rate constant [m/s]
- $\alpha_a$ and $\alpha_c$: charge-transfer coefficients, both 0.5

Both equations have the same structure. With

```math
e_a = \exp\left(\frac{\alpha_aF\eta}{RT}\right), \qquad e_c = \exp\left(-\frac{\alpha_cF\eta}{RT}\right)
```

each of them reads

```math
i = aFk^0c_R^{\alpha_c}c_O^{\alpha_a}\left[\frac{c^s_O}{c_O}e_c-\frac{c^s_R}{c_R}e_a\right]
```

- $c_R$: reduced species, $c_{II}$ or $c_{IV}$
- $c_O$: oxidised species, $c_{III}$ or $c_{V}$

### Eliminating the surface concentrations

The surface concentrations are found from a quasi-equilibrium balance between the reaction rate and the mass transfer from the bulk to the fibre surface, as suggested by He et al. [12]:

```math
k_m\left(c_R-c^s_R\right) = -\frac{i}{aF}, \qquad k_m\left(c_O-c^s_O\right) = \frac{i}{aF}
```

- $k_m$: local mass-transfer coefficient [m/s]

Solving these two linear equations gives

```math
c^s_O = \frac{A\,c_R+(1+A)\,c_O}{1+A+B}, \qquad c^s_R = \frac{B\,c_O+(1+B)\,c_R}{1+A+B}
```

```math
A = \frac{k^0}{k_m}c_R^{\alpha_c-1}c_O^{\alpha_a}e_a, \qquad B = \frac{k^0}{k_m}c_R^{\alpha_c}c_O^{\alpha_a-1}e_c
```

- $A$ and $B$: ratios of the anodic and cathodic reaction rates to the mass-transfer rate [-]

Inserting them into the Butler–Volmer equation:

```math
\frac{c^s_O}{c_O}e_c-\frac{c^s_R}{c_R}e_a = \frac{1}{1+A+B}\left[e_c-e_a+A\,e_c\frac{c_R+c_O}{c_O}-B\,e_a\frac{c_R+c_O}{c_R}\right]
```

The last two terms cancel, because $A e_c/c_O = B e_a/c_R$. The transfer current density therefore has the closed form

```math
i = i_0\,\frac{e_c-e_a}{1+A+B}, \qquad i_0 = aFk^0c_R^{\alpha_c}c_O^{\alpha_a}
```

- $i_0$: volumetric exchange current density [A/m³]

This is the form implemented in `vrfbFoam`. The factor $1/(1+A+B)$ represents the mass-transfer limitation:

- For $k_m\to\infty$ it tends to 1, and the Butler–Volmer equation with bulk concentrations is recovered.
- For a large anodic overpotential, the current tends to the limiting value $-aFk_mc_R$.
- For a large cathodic overpotential, it tends to $aFk_mc_O$.

## 7. Temperature dependence of the kinetic parameters

*Implemented in `readVRFBProperties.H`; $k_m$ in `electrochemistryEqn.H`.*

The standard potentials depend linearly on temperature through the entropy change of the half-cell reactions [13]:

```math
E^0_k = E^0_{k,ref}+\frac{\Delta S_k}{nF}(T-T_{ref}), \qquad n = 1
```

- $\Delta S_k$: entropy change, 21.7 J/(mol K) for the negative and 100 J/(mol K) for the positive electrode
- $n$: number of electrons transferred

The reaction rate constants follow an Arrhenius law:

```math
k^0_k = k^0_{k,ref}\exp\left[\frac{nFE^0_k}{R}\left(\frac{1}{T_{ref}}-\frac{1}{T}\right)\right]
```

The local mass-transfer coefficient is approximated from the local velocity [14]:

```math
k_m = 8.85\times10^{-4}\,|\mathbf{u}|^{0.9}
```

### Model parameters

Electrode parameters and material properties [12]:

| Parameter | Symbol | Value |
|-----------|--------|-------|
| Standard potential at 298.15 K, negative | $E^0_{neg,ref}$ | −0.255 V |
| Standard potential at 298.15 K, positive | $E^0_{pos,ref}$ | 1.004 V |
| Charge-transfer coefficients, both electrodes | $\alpha_a$, $\alpha_c$ | 0.5 |
| Standard rate constant at 298.15 K, negative | $k^0_{neg,ref}$ | 1.7 × 10⁻⁷ m/s |
| Standard rate constant at 298.15 K, positive | $k^0_{pos,ref}$ | 6.8 × 10⁻⁷ m/s |
| Proton diffusivity | $D_{H}$ | 9.3 × 10⁻⁹ m²/s |
| Sulphate diffusivity | $D_{SO_4}$ | 1.1 × 10⁻⁹ m²/s |
| Electrode material conductivity | $\sigma_s$ | 5000 S/m |
| Membrane conductivity | $\sigma_m$ | 12 S/m |

## 8. Boundary conditions

The electrolyte composition at the inlets is set by the inlet SOC and the total vanadium concentration. The sulphate concentration is constant, 3.875 M.

```math
c^{in}_{II} = c^{in}_{V} = SOC_{in}\,c_V^0, \qquad c^{in}_{III} = c^{in}_{IV} = (1-SOC_{in})\,c_V^0
```

```math
c^{in}_{H,neg} = 4+(SOC_{in}-0.5)\,c_V^0, \qquad c^{in}_{H,pos} = 4+(SOC_{in}+0.5)\,c_V^0
```

- $c_V^0$: total vanadium concentration, 1.5 M
- All concentrations in these equations are in mol/l; the case files use mol/m³

The inlet velocity follows from the total flow rate, which is shared by the inflow channels, each represented by two halves:

```math
v_{in} = \frac{Q_{in}}{2n_cA_{in}}, \qquad A_{in} = \frac{w_c}{2}h_c
```

- $v_{in}$: inlet velocity [m/s]
- $Q_{in}$: total flow rate [m³/s]
- $n_c$: number of inflow channels
- $A_{in}$: inlet area of a half channel [m²]

For the base case, 30 ml/min gives 5 × 10⁻⁸ m³/s per half channel and an inlet velocity of 0.1 m/s.

| Boundary | Condition |
|----------|-----------|
| Outlets | $p=0$, zero normal gradient of the concentrations |
| `sides`: planes through the channel centre lines | Symmetry for flow, species and charge |
| `negRib`: negative electrode and current collector | $\phi_s=0$ |
| `posRib`, potentiostatic mode | $\phi_s=V_{work}$ |
| `posRib`, galvanostatic mode | $\partial\phi_s/\partial n=-i_c/\sigma_s^{eff}$ |
| All other boundaries | Impermeable to mass, species and charge |

- $V_{work}$: imposed cell voltage, `Vcell` [V]
- $i_c$: current density through the rib [A/m²]. It is the current density on the active area, `iApp`, times `ribFactor` = 2, because the current enters only through the rib

## References

1. J. H. Ferziger, M. Peric, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
2. S. Jayanti, *Computational Fluid Dynamics for Engineers and Scientists*, Springer, 2018.
3. S. Zhu, R. H. Pelton, K. Collver, "Mechanistic modelling of fluid permeation through compressible fiber beds", *Chem. Eng. Sci.* 50 (1995) 3557–3572.
4. S. Yin, L. Zhou, X. Du, Y. Yang, "Influence of temperature on performance of all vanadium redox flow battery: analysis of ionic mass transfer", *Ionics* 25 (2019) 593–606.
5. S. Ressel, F. Bill, L. Holtz, N. Janshen, A. Chica, T. Flower, C. Weidlich, T. Struckmann, "State of charge monitoring of vanadium redox flow batteries using half cell potentials and electrolyte density", *J. Power Sources* 378 (2018) 776–783.
6. R. Carta, S. Palmas, A. M. Polcaro, G. Tola, "Behaviour of a carbon felt flow by electrodes part I: mass transfer characteristics", *J. Appl. Electrochem.* 21 (1991) 793–798.
7. J. Newman, K. E. Thomas-Alyea, *Electrochemical Systems*, John Wiley & Sons, 2012.
8. A. A. Shah, M. J. Watt-Smith, F. C. Walsh, "A dynamic performance model for redox-flow batteries involving soluble species", *Electrochim. Acta* 53 (2008) 8087–8100.
9. S. Corcuera, M. Skyllas-Kazacos, "State-of-charge monitoring and electrolyte rebalancing methods for the vanadium redox flow battery", *Eur. Chem. Bull.* 1 (2012) 511–519.
10. K. Oh, H. Yoo, J. Ko, S. Won, H. Ju, "Three-dimensional, transient, nonisothermal model of all-vanadium redox flow batteries", *Energy* 81 (2015) 3–14.
11. Q. Zheng, H. Zhang, F. Xing, X. Ma, X. Li, G. Ning, "A three-dimensional model for thermal analysis in a vanadium flow battery", *Appl. Energy* 113 (2014) 1675–1685.
12. Q. He, Z. Li, D. Zhao, J. Yu, P. Tan, M. Guo, T. Liao, T. Zhao, M. Ni, "A 3D modelling study on all vanadium redox flow battery at various operating temperatures", *Energy* 282 (2023) 128934.
13. X. L. Zhou, T. S. Zhao, L. An, Y. K. Zeng, L. Wei, "Modeling of ion transport through a porous separator in vanadium redox flow batteries", *J. Power Sources* 327 (2016) 67–76.
14. X. You, Q. Ye, P. Cheng, "The dependence of mass transfer coefficient on the electrolyte velocity in carbon felt electrodes: determination and validation", *J. Electrochem. Soc.* 164 (2017) E3386–E3394.
