# Orbital Environmental Modeling

This study compares simplified physical models with MATLAB Aerospace Toolbox models of the atmospheric, geomagnetic and gravitational environments encountered by a spacecraft in low Earth orbit. The objective is to characterize environmental variability and assess the limitations of lower-fidelity models relevant to spacecraft dynamics and disturbance torques.

## Run the study

From the repository root, run:

```matlab
setup_spacecraft();
compare_orbital_environment
```

Requires MATLAB and Aerospace Toolbox, including installed magnetic-model data. The script generates three figures and exports them to `results/orbital_environment.pdf`.

## Orbital configuration

| Parameter | Value |
|---|---|
| Prescribed orbit | Circular, 500 km nominal altitude |
| Inclination | 97.4° |
| Epoch | 21 June 2025, 12:00 UTC |
| Sampling | 1,440 points over one revolution |

The inertial trajectory is transformed into Earth-fixed coordinates using an approximate Greenwich mean sidereal angle and constant Earth rotation rate. With N denoting ECI and E denoting ECEF,

```math
{}_{E}\mathbf r={}^{E}C^{N}{}_{N}\mathbf r
```

Geodetic latitude, longitude and altitude are then obtained using `ecef2lla`. The prescribed radius is constant, but the geodetic altitude can vary because of Earth's ellipsoidal reference surface.

## 1. Atmospheric density

The NRLMSISE-00 atmosphere model (`atmosnrlmsise00`) is evaluated under three illustrative solar and geomagnetic conditions and compared with a constant reference density of 5 × 10⁻¹³ kg/m³.

| Conditions | F10.7 | ap |
|---|---:|---:|
| Quiet | 70 | 4 |
| Moderate | 150 | 15 |
| Active | 250 | 40 |

The script plots density over the orbit and reports the orbit-sampled mean and its ratio to the reference density. If all other aerodynamic factors are held fixed, aerodynamic disturbance torque scales linearly with density. The COESA atmosphere is also evaluated at 500 km, outside its valid altitude range; it returned NaN for density in the reference run.

## 2. Geomagnetic field

An inertially fixed tilted dipole model is compared with WMM2025 (`wrldmagm`), with IGRF as a fallback if the specified WMM call fails. The simplified dipole field is

```math
{}_{N}\mathbf B_{\mathrm{dip}}=
\frac{\mu_m}{r^3}
\left[3({}_{N}\hat{\mathbf m}\cdot{}_{N}\hat{\mathbf r}){}_{N}\hat{\mathbf r}-{}_{N}\hat{\mathbf m}\right]
```

Toolbox field components in the local north-east-down (D) frame are converted from nT to tesla and transformed to inertial coordinates through ECEF:

```math
{}_{N}\mathbf B=({}^{E}C^{N})^T({}^{D}C^{E})^T{}_{D}\mathbf B
```

A third model rotates the tilted dipole with Earth to isolate the effect of the fixed-dipole assumption. The script reports maximum relative field-magnitude differences and angular differences.

## 3. Gravitational field

The point-mass acceleration is compared with degree-2 and degree-4 zonal gravity models using `gravityzonal`.

```math
{}_{E}\mathbf g_0=-\frac{\mu}{r^3}{}_{E}\mathbf r
```

The perturbation is quantified using the vector difference rather than the difference of acceleration magnitudes:

```math
\epsilon_{J_2}=
\frac{\|{}_{E}\mathbf g_{J_2}-{}_{E}\mathbf g_0\|_2}
{\|{}_{E}\mathbf g_0\|_2}
```

The script also evaluates the additional contribution of degrees 3–4 relative to central gravity.

## Results and scope

The reference run selected WMM2025. The original magnetic-field comparison plots show a maximum model-versus-fixed-dipole directional difference of approximately 15°, and a fixed-versus-rotating dipole difference of approximately 9° (rounded visual estimates). The driver prints the precise maxima, atmospheric density ratios and gravity perturbation fractions when executed.

These are standalone environment-model comparisons, not a coupled orbit or attitude simulation. The solar inputs are illustrative rather than historical measurements, and the coordinate transformation omits higher-order Earth orientation corrections. The [gravity-gradient study](../gravity-gradient/README.md) uses a separate analytical torque model; these atmosphere and magnetic field histories are not fed into that simulation.
