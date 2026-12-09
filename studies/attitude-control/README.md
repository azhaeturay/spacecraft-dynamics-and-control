# Spacecraft Attitude Control

These MATLAB studies cover inertial pointing with quaternion feedback, magnetic B-dot detumbling, and single-axis reaction-wheel pitch regulation. Each driver uses its own spacecraft parameters and initial conditions.

## Run the studies

Open the repository root in MATLAB R2026a and run the desired driver. The three studies use base MATLAB, reset the workspace, and write their figures to `results/`.

```matlab
setup_spacecraft();
quaternion_inertial_pointing
magnetic_bdot_detumbling
reaction_wheel_pitch_control
```

## Quaternion inertial pointing

[quaternion_inertial_pointing.m](quaternion_inertial_pointing.m) integrates Euler’s equation with $J=\mathrm{diag}(1500,1700,1400)$ kg·m² and propagates the passive scalar-last quaternion $q={}^{B}q^{N}$. The target is the inertial attitude $q=[0,0,0,1]^T$ or its antipode. The simulation starts at a 150° rotation about a diagonal axis with zero angular rate. The applied disturbance is a prescribed body-axis-3 gravity-gradient harmonic,

```math
{}_{B}\mathbf d = \begin{bmatrix}0\\0\\\frac{3}{2}n^2(J_2-J_1)\sin(2nt)\end{bmatrix}.
```

With the body rate relative to inertial space denoted by ${}_{B}\boldsymbol\omega_{B/N}$, the unsaturated feedback law is

```math
{}_{B}\mathbf u=-k\,s(q_4)\mathbf q_v-D\,{}_{B}\boldsymbol\omega_{B/N},\qquad
k=2J_3\omega_n^2,\qquad D=2\zeta\omega_n J.
```

Here $\omega_n=0.05$ rad/s sets the nominal third-axis design and $\zeta=0.9$ sets the rate damping. The sign-aware law sets $s(q_4)=-1$ for $q_4<0$ and $+1$ otherwise. The comparison without sign selection uses $s=+1$ throughout. A separate case scales the torque vector to a Euclidean magnitude of at most 1 N·m, keeping its direction.

The physical error is $2\cos^{-1}(|q_4|)$ for a unit quaternion. The 2% settling time uses the first output sample after the last sample beyond 3° in the 600 s run. Total rotation is the integral of the body-rate magnitude.

| Case | Peak torque (N·m) | 2% settling time (s) | Total rotation (°) |
|---|---:|---:|---:|
| Unlimited torque | 6.7615 | 124.7 | 151.05 |
| 1 N·m torque limit | 1.0000 | 150.1 | 151.01 |
| Opposite initial quaternion, sign-aware | 6.7615 | 124.7 | 151.05 |
| Opposite initial quaternion, fixed sign | 6.7615 | 146.0 | 211.56 |

![Pointing error and torque magnitude for unlimited and torque-limited cases](../../figures/pointing_saturation_comparison.png)

The two antipodal initial quaternions represent the same physical attitude. The fixed-sign law adds 60.5021° of rotation in this scenario. See the [unwinding comparison](../../figures/pointing_unwinding_comparison.png) for the quaternion scalar, physical error, and cumulative rotation.

## Magnetic B-dot detumbling

[magnetic_bdot_detumbling.m](magnetic_bdot_detumbling.m) propagates the body rate and $q={}^{B}q^{L}$ for three revolutions of a prescribed 550 km, 97.6° circular orbit. The [centered dipole model](../environmental-modeling/README.md#4-residual-magnetic-disturbance-torque) uses $\mu_m=7.746\times10^{15}$ T·m³. The angular rate ${}_{L}\boldsymbol\omega_{L/N}=[0,-n,0]^T$ is transformed to body coordinates before subtracting it from the inertial body rate for quaternion propagation:

```math
{}_{B}\boldsymbol\omega_{B/L}
={}_{B}\boldsymbol\omega_{B/N}
-{}^{B}C^{L}{}_{L}\boldsymbol\omega_{L/N}.
```

Independent additive Gaussian measurement samples with 100 nT standard deviation per axis are drawn once per second. Each case resets the generator with `rng(1,'twister')`, so all controllers receive the same sequence of noise samples. The measured body-frame field derivative is the backward difference of successive samples. The proportional law commands ${}_{B}\mathbf m=-k\,{}_{B}\widehat{\dot{\mathbf B}}$. The bang-bang law commands the opposite sign of the estimate on each axis. Both use a per-axis limit of ±0.2 A·m². The commanded dipole is held between samples, and Euler’s equation uses the torque ${}_{B}\mathbf M_c={}_{B}\mathbf m\times{}_{B}\mathbf B$ from the modeled field. RK4 advances the state with a 0.5 s step, followed by quaternion normalization.

| Controller | First crossing ≤ 0.5°/s (min) | Stays < 0.5°/s through final sample from (min) | Final rate (°/s) |
|---|---:|---:|---:|
| Bang-bang | 97.3167 | 98.6583 | 0.26255 |
| Proportional, $k=10^4$ | 222.9500 | 222.9750 | 0.28500 |
| Proportional, $k=10^5$ | 17.2833 | 17.2833 | 0.14281 |
| Proportional, $k=10^6$ | 85.1000 | 90.2500 | 0.17702 |

![Body-rate magnitude for four magnetic detumbling controllers over three orbits](../../figures/bdot_controller_comparison.png)

First crossing is the first recorded sample at or below 0.5°/s. `SustainedBelow_min` is the earliest recorded time at which that sample and every subsequent sample are strictly below 0.5°/s. If the final sample does not satisfy the threshold, this metric is `NaN`. The three-revolution run ends at its last 0.5 s sample, **17,214 s (286.90 min)**. These metrics apply to this finite set of samples in one seeded, ideal-dipole scenario. Control torque is perpendicular to the instantaneous magnetic field.

## Reaction-wheel pitch control

[reaction_wheel_pitch_control.m](reaction_wheel_pitch_control.m) regulates LVLH-relative pitch in the small-angle gravity-gradient model under a constant disturbance $d_2=10^{-5}$ N·m. The state is pitch, pitch rate, and wheel angular momentum. The wheel receives $+u_2$ while the spacecraft receives the reaction torque $-u_2$.

```math
\begin{aligned}
J_2\ddot\theta &= -K\theta-u_2+d_2,\qquad K=3n^2(J_1-J_3),\\
u_2 &= K_P\theta+K_D\dot\theta,\qquad \dot h_s=u_2,\\
K_P&=J_2\omega_n^2-K,\qquad K_D=2\zeta\omega_n J_2.
\end{aligned}
```

The analytical equilibrium pitch $\theta_{\rm ss}=d_2/(K+K_P)$ and the simulated pitch at five orbits both round to 0.089525°. Wheel momentum reaches 0.293581 N·m·s in that run. The estimated time to reach 1 N·m·s is 16.9974 orbits, extrapolated with the steady-state wheel torque. The equations model an ideal wheel and use the momentum limit as a diagnostic threshold.

![Closed-loop pitch, commanded wheel torque, and wheel momentum over five orbits](../../figures/reaction_wheel_pitch_response.png)

See the [verification record](../../verification/README.md#attitude-control-and-magnetic-disturbance-checks) for the numerical comparisons and reproduction checks.
