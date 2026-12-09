# Spacecraft Dynamics & Control

A collection of MATLAB and Simulink studies of spacecraft attitude dynamics and control, orbital propagation, and environmental disturbances.

The project emphasizes physics-based modeling, numerical integration, and simulation verification through analytical comparisons, conservation laws, and independent numerical implementations.

The [attitude-control studies](studies/attitude-control/README.md) feature quaternion feedback for inertial pointing and magnetic B-dot detumbling. In the pointing case, a **1 N·m** torque limit increases the 2% settling time from **124.7 to 150.1 s**. In the seeded detumbling case, the fastest tested gain brings the rate below **0.5°/s** at **17.28 min**, and it stays below that threshold at every remaining sample through **286.90 min**. A companion reaction-wheel study compares steady-state pitch error with an analytical prediction and tracks wheel momentum under a constant disturbance.

![Pointing error and commanded torque magnitude with and without a 1 N·m torque limit](figures/pointing_saturation_comparison.png)

![Body-rate comparison for four magnetic B-dot controllers over three revolutions](figures/bdot_controller_comparison.png)

A featured study compares nonlinear spacecraft attitude dynamics in Simulink's Aerospace Blockset and a separate MATLAB `ode45` implementation along a prescribed 500 km circular orbit. Across five orbital revolutions, the maximum attitude disagreement between the two implementations was **0.0000634°**, measured from the relative direction cosine matrix (DCM).

![LVLH roll, pitch and yaw, comparing Simulink and MATLAB over five orbits](figures/gravity_gradient_comparison.png)

**Orbit and attitude coupling.** Orbital position supplies the nadir direction and gravity-gradient coefficient. Both attitude solvers use the same prescribed, unperturbed orbit. A separate propagation study enables J2 and measures nodal precession.

## Run the demonstrations

Open the repository root in a fresh MATLAB session. The study scripts clear workspace variables and close figures. The default demonstration integrates a torque-free body for 1,200 s using base MATLAB.

```matlab
main
test_attitude_utilities
```

Run the attitude-control studies from the repository root using base MATLAB. Each driver writes its plots to `results/`.

```matlab
setup_spacecraft();
quaternion_inertial_pointing
magnetic_bdot_detumbling
reaction_wheel_pitch_control
```

To reproduce the five-orbit comparison, use the MATLAB command window so the Simulink models can resolve their base-workspace inputs.

```matlab
setup_spacecraft();
compare_attitude_integrations
```

The script runs the orbit model itself, sets the inertia and initial attitude, switches the applied torque off for a conservation check, then enables it for the five-orbit run. The PDF export is written to `results/gravity_gradient_verification.pdf`. The scripts change loaded model settings in memory. Use a fresh session to start from the saved configuration.

## Engineering studies

| Study | Implementation and verification |
|---|---|
| [Attitude kinematics](studies/attitude-kinematics/README.md) | Compose passive rotations, convert DCMs to scalar-last quaternions, and compare body-frame nadir from a DCM and quaternion. |
| [Nonlinear rigid-body dynamics](studies/rigid-body-dynamics/README.md) | Integrate Euler’s equations with a full inertia tensor. Compare a forced spinning-body response with its linearized analytical solution. |
| [Attitude control](studies/attitude-control/README.md) | Compare torque-limited quaternion pointing and unwinding, sampled magnetic B-dot controllers, and reaction-wheel pitch regulation. |
| [Orbital environment](studies/environmental-modeling/README.md) | Compare atmosphere, magnetic field, and zonal gravity models. Evaluate residual magnetic torque at three inclinations. |
| [Orbital propagation](studies/orbital-propagation/README.md) | Check two-body radius and speed, construct LVLH axes, and compare the J2 nodal rate against its first-order secular prediction. |
| [Gravity-gradient attitude dynamics](studies/gravity-gradient/README.md) | Compare torque-free invariants, pitch libration, and full DCM attitude differences across two implementations. |
| [Rotational stability](studies/rotational-stability/README.md) | Perturb two principal-axis spin states with internal energy dissipation and track the redistribution of angular momentum. |

## Attitude model and frame conventions

The gravity-gradient attitude model integrates Euler’s rotational equation in body axes,

```math
J\dot{\boldsymbol{\omega}}=\mathbf M_g-\boldsymbol{\omega}\times(J\boldsymbol{\omega})
```

where the gravity-gradient torque is

```math
\mathbf M_g=\frac{3\mu}{\|{}_{N}\mathbf r\|^3}\left({}_{B}\mathbf c_3\times(J{}_{B}\mathbf c_3)\right).
```

The unit nadir vector expressed in body coordinates is

```math
{}_{B}\mathbf c_3={}^{B}C^{N}\left(-\frac{{}_{N}\mathbf r}{\|{}_{N}\mathbf r\|}\right).
```

The attitude quaternion is propagated using

```math
\dot q=\frac{1}{2}\Omega(\boldsymbol{\omega})q,\qquad q={}^{B}q^{N},
```

with the scalar-last convention and

```math
\Omega(\boldsymbol{\omega})=
\begin{bmatrix}
0 & \omega_3 & -\omega_2 & \omega_1\\
-\omega_3 & 0 & \omega_1 & \omega_2\\
\omega_2 & -\omega_1 & 0 & \omega_3\\
-\omega_1 & -\omega_2 & -\omega_3 & 0
\end{bmatrix}.
```

The MATLAB attitude state consists of seven components: three body angular rates and four quaternion components, subject to the unit-quaternion constraint. The driver explicitly reorders quaternion components at Aerospace Toolbox interfaces that use the scalar-first convention.

The quaternion pointing study also propagates an inertial-to-body quaternion. The detumbling study instead propagates an LVLH-to-body quaternion, using the body rate relative to LVLH in the kinematics and the inertial body rate in Euler’s equation.

In this repository’s mathematical notation, ${}^{B}C^{A}$ maps vector components from frame A to frame B, and ${}^{B}q^{A}$ represents the corresponding attitude rotation. A left subscript on a vector denotes the frame in which its components are expressed.

| Frame or transform | Convention in the studies |
|---|---|
| Inertial $N$ | Earth-centered reference for orbital position and velocity. The numerical orbit block uses ICRF output. |
| Earth-fixed | ECI positions are rotated through an approximate Greenwich sidereal angle to obtain ECEF coordinates for the environment models. |
| LVLH $L$ | For the circular orbit, axes point along track, opposite the orbit normal, and toward nadir. |
| Body $B$ | ${}^{B}C^{N}$ maps inertial vector components into body axes. The displayed gravity-gradient angles are extracted from ${}^{B}C^{L}={}^{B}C^{N}({}^{L}C^{N})^{T}$. |

## Selected numerical checks

| Quantity | Recorded result | Interpretation |
|---|---:|---|
| DCM reconstruction error | 3.0657 × 10⁻¹⁶ | Frobenius norm of the reconstructed DCM minus the input DCM. |
| Maximum quaternion norm error | 7.280 × 10⁻¹⁰ | Maximum absolute departure from unit norm in the 20-minute torque-free MATLAB case. |
| Relative angular momentum drift | 2.902 × 10⁻¹⁰ | One-orbit torque-free Simulink test. |
| Relative kinetic energy drift | 6.903 × 10⁻¹⁰ | One-orbit torque-free Simulink test. |
| J2 nodal precession rate | +0.991477 °/day | Five-orbit numerical fit; 0.62% above the first-order secular prediction (+0.985384 °/day). |
| Pitch libration period | 117.06 min | 0.29% above the small-angle prediction (116.71 min). |
| Maximum attitude disagreement | 6.3363 × 10⁻⁵° | MATLAB vs. Simulink over five prescribed orbits. |

The two attitude integrations share the prescribed trajectory and gravity-gradient torque law. Their agreement checks implementation consistency, not absolute accuracy against physical flight data.

![J2 nodal precession and the first-order secular prediction](figures/j2_nodal_precession.png)

The [verification record](verification/README.md) documents the MATLAB R2026a Update 5 results, comparisons with reference runs, and commands to reproduce the checks.

## Requirements and organization

R2026a is the source Simulink model release and the target for reproduction. The default demo, utility tests, and attitude-control drivers use base MATLAB. The environment and toolbox attitude studies use Aerospace Toolbox, and the environment comparison requires installed magnetic model data. The propagation and gravity-gradient studies also use Simulink and Aerospace Blockset. Pitch-extrema detection uses Signal Processing Toolbox (`findpeaks`) and Statistics and Machine Learning Toolbox (`range`).

| Location | Contents |
|---|---|
| `studies/` | MATLAB driver scripts and study-specific equations, dependencies, and checks |
| `models/` | Orbit Propagator and quaternion gravity-gradient models |
| `utilities/` | Scalar-last quaternion composition and conversion, cross-product matrix, and circular-orbit dipole field |
| `figures/` | Selected plots from the original simulations |
| `verification/` | Tests, evidence, and reproduction notes |
| `results/` | Local exports created on demand |

These studies were developed through graduate coursework in spacecraft dynamics and control.

## References

- MathWorks, [Orbit propagation methods](https://www.mathworks.com/help/aeroblks/orbit-pop-algorithms.html) and [6DOF (Quaternion)](https://www.mathworks.com/help/aeroblks/6dofquaternion.html).
- MathWorks, [Aerospace Toolbox documentation](https://www.mathworks.com/help/aerotbx/index.html).
