# Validation and results

All results are for the `vrfbUnitCell` geometry: a 2 mm × 16 mm active area, 1 mm electrodes with porosity 0.9 and 10 µm fibres, and a 50 µm membrane.

## Grid independence

T = 293.15 K, SOC = 0.5, Q = 20 ml/min.

| Cells | Pressure drop, negative [m²/s²] | Pressure drop, positive [m²/s²] | Current density [mA/cm²] |
|------:|------:|------:|------:|
| 236 800 | 0.5641 | 0.4331 | 502.5048 |
| 473 600 | 0.5654 | 0.4345 | 502.1461 |
| 947 200 | 0.5669 | 0.4352 | 502.0706 |
| 1 894 400 | 0.5691 | 0.4369 | 502.0778 |

Pressure drops are kinematic; multiply by the electrolyte density for Pa. The current density differs by 0.085 % between the coarsest and finest mesh, so the 236 800-cell mesh is used.

## Validation

### Galvanostatic: cell voltage against SOC

60 mA/cm², 20 ml/min, 293.15 K, compared with the experiments of Yin et al. [1].

<img src="figures/validation_galvanostatic.png" width="560" alt="Cell voltage against SOC, vrfbFoam and the experiments of Yin et al.">

The model follows the measured curve, with a slightly higher voltage over most of the range. The difference grows below a SOC of about 0.15, where the measured voltage falls earlier.

### Potentiostatic: polarisation curve

SOC = 0.5, 30 ml/min, 293.15 K, compared with the simulations of He et al. [2].

<img src="figures/validation_potentiostatic.png" width="560" alt="Polarisation curve, vrfbFoam and the simulations of He et al.">

The curves agree well. At the lowest voltages, `vrfbFoam` gives a slightly higher current density.

(The numbers [25] and [15] in the figure legends are Yin et al. and He et al.)

### Consistency of the two modes

SOC = 0.5, 30 ml/min, 293.15 K.

| Mode | Imposed | Result | Iterations |
|------|---------|--------|-----------:|
| Galvanostatic | 60 mA/cm² | 1.271 V | 10 180 |
| Potentiostatic | 1.271 V | 59.857 mA/cm² | 1 710 |

Both modes give the same distribution of the volumetric current density in the positive electrode (plane x = 8 mm):

<img src="figures/mode_comparison_ipos.png" width="700" alt="Volumetric current density in the positive electrode in both modes">

The potentiostatic mode needs about six times fewer iterations, so it is the better choice for polarisation curves.

## Effect of operating conditions

### Temperature

SOC = 0.5, 30 ml/min.

<img src="figures/effect_temperature.png" width="560" alt="Polarisation curves at 273.15, 293.15 and 323.15 K">

A higher temperature gives faster kinetics and a higher ionic conductivity, so the current density at a given voltage increases. At 323.15 K the curve bends at low voltage, where the supply of reactant becomes limiting.

Positive half-cell at 0.8 V, plane x = 8 mm. Left to right: 273.15 K, 293.15 K, 323.15 K.

| Quantity | Distribution |
|----------|--------------|
| Local current density | <img src="figures/contour_current_density.png" width="600" alt="Local current density"> |
| Velocity | <img src="figures/contour_velocity.png" width="600" alt="Velocity"> |
| VO₂⁺ bulk concentration | <img src="figures/contour_cV5_bulk.png" width="600" alt="Bulk concentration of V(V)"> |
| VO₂⁺ surface concentration | <img src="figures/contour_cV5_surface.png" width="600" alt="Surface concentration of V(V)"> |

The velocity hardly changes with temperature. The surface concentration falls as the reaction becomes faster.

### Flow rate and SOC

293.15 K. Left: SOC = 0.5. Right: 30 ml/min.

<img src="figures/effect_flow_rate.png" width="420" alt="Polarisation curves at 10, 30 and 60 ml/min"> <img src="figures/effect_soc.png" width="420" alt="Polarisation curves at SOC 0.2, 0.5 and 0.8">

A higher flow rate raises the mass-transfer coefficient and the reactant supply. At 10 ml/min the cell reaches its limiting current. A higher SOC raises both the open-circuit voltage and the reactant concentration at the fibre surface.

## References

1. S. Yin, L. Zhou, X. Du, Y. Yang, "Influence of temperature on performance of all vanadium redox flow battery: analysis of ionic mass transfer", *Ionics* 25 (2019) 593–606. https://doi.org/10.1007/s11581-018-2626-z
2. Q. He et al., "A 3D modelling study on all vanadium redox flow battery at various operating temperatures", *Energy* 282 (2023) 128934. https://doi.org/10.1016/j.energy.2023.128934
