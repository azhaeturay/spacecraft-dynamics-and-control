# Orbital Environmental Modeling

These studies compare simplified physical models with MATLAB Aerospace Toolbox models of the atmospheric, geomagnetic and gravitational environments encountered by a spacecraft in low Earth orbit. A separate calculation evaluates the disturbance torque from a fixed residual spacecraft dipole over three prescribed circular orbits.

## Run the studies

From the repository root, run:

```matlab
setup_spacecraft();
compare_orbital_environment
residual_magnetic_disturbance
```

Both drivers require MATLAB and Aerospace Toolbox. The environment comparison uses installed magnetic-model data and exports three figures to `results/orbital_environment.pdf`. The residual torque driver uses `angle2dcm` and exports the torque comparison to `results/residual_magnetic_torque.png`.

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

## 4. Residual magnetic disturbance torque

[residual_magnetic_disturbance.m](residual_magnetic_disturbance.m) computes the field for inclinations of 0°, 45°, and 90° over one revolution each at a radius of 6,878 km. It uses a centered Earth dipole aligned with the spin axis and samples 1,000 times per orbit. In LVLH axes ordered along track, opposite the orbit normal, and toward nadir, the field is

```math
{}_{L}\mathbf B=\frac{\mu_m}{r^3}
\begin{bmatrix}\sin i\cos nt\\-\cos i\\2\sin i\sin nt\end{bmatrix},
\qquad
{}_{B}\mathbf M_m={}_{B}\mathbf m_{\rm res}\times({}^{B}C^{L}{}_{L}\mathbf B).
```

The body frame is aligned with LVLH in these cases. The residual moment is $[1,1,1]^T$ A·m² in body axes. The model uses $\mu_m=7.96\times10^{15}$ T·m³. The [B-dot study](../attitude-control/README.md#magnetic-b-dot-detumbling) shares the LVLH field calculation and uses its own orbit and dipole constant.

| Inclination | Peak disturbance torque |
|---:|---:|
| 0° | 34.597 μN·m |
| 45° | 65.005 μN·m |
| 90° | 71.766 μN·m |

![Residual magnetic disturbance torque magnitude over one orbit at three inclinations](../../figures/residual_magnetic_torque.png)

## Results and scope

The reference run selected WMM2025. Its maximum directional difference from the fixed tilted dipole was 14.7115°. The fixed and rotating tilted dipoles differed by up to 9.2882°. The driver also reports atmospheric density ratios and gravity perturbation fractions.

Both drivers use prescribed orbits and evaluate the models without propagating the attitude response to the calculated loads. The solar inputs are illustrative, and the coordinate transformation omits higher-order Earth orientation corrections. The [gravity-gradient study](../gravity-gradient/README.md) uses a separate analytical torque model.
