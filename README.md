# vrfbFoam

Developed by Ravi Teja Yakkala and Dr. Sreenivas Jayanti from the Department of Chemical Engineering of Indian Institute of Technology Madras (IIT Madras).

An OpenFOAM based solver built for simulations on all-Vanadium Redox Flow Batteries (VRFB), to systematically investigate the complex fluid-electrochemical coupling in an open-source numerical solver. vrfbFoam fully couples 3D CFD with species mass transport, charge conservation, and electrochemical kinetics at specified operating conditions.

- Navier–Stokes / Brinkman flow (porous electrodes via fvOptions)
- Nernst–Planck transport of V2+, V3+, VO2+, VO2+, H+, SO4 2-
- Ionic and electronic potentials with Newton-linearised Butler–Volmer sources
- Temperature-dependent properties and kinetics
- Automatic polarisation sweep (OCV → 0.15 V) in a single run

**Status:** under development. The solver compiles; verification and
validation are in progress.

## Requirements
OpenFOAM v2412 (openfoam.com)

## Build
```bash
cd src/vrfbFoam
wmake
```

## Run the tutorial
```bash
cp -r tutorials/vrfbUnitCell $FOAM_RUN/
cd $FOAM_RUN/vrfbUnitCell
./Allrun
```
The polarisation curve is written to `polarization.dat`.

## Reference
Q. He et al., "A 3D modelling study on all vanadium redox flow battery at
various operating temperatures", Energy 282 (2023) 128934.
https://doi.org/10.1016/j.energy.2023.128934

## Licence
GPL-3.0 (derived from OpenFOAM's simpleFoam).

This offering is not approved or endorsed by OpenCFD Limited, producer and
distributor of the OpenFOAM software via www.openfoam.com, and owner of the
OPENFOAM® and OpenCFD® trade marks.

