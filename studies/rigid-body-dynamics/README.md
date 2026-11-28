# Nonlinear Rigid-Body Dynamics

Two MATLAB studies investigate spacecraft rotational motion: torque-free attitude propagation with a full inertia tensor, and the forced response of an axisymmetric spinning spacecraft. The simulations use conservation laws and analytical solutions to assess numerical accuracy and modeling assumptions.

## Run the studies

From the repository root, run each study separately in the MATLAB command window:

```matlab
setup_spacecraft();
torque_free_rigid_body
spinning_body_forced_response
```

Both require only base MATLAB and use `ode45`. Each script clears the workspace and closes existing figures. The torque-free study is also the default `main` demonstration.

## 1. Torque-free attitude propagation

[torque_free_rigid_body.m](torque_free_rigid_body.m) integrates Euler's rotational dynamics and scalar-last quaternion kinematics in a seven-component state (three body rates and four quaternion components). The inertia tensor includes nonzero products of inertia.

```math
J\dot{\boldsymbol{\omega}}=\mathbf M-\boldsymbol{\omega}\times(J\boldsymbol{\omega}),\qquad \mathbf M=\mathbf 0
```

```math
{}^{B}\dot q^{N}=\frac{1}{2}\Omega({}_{B}\boldsymbol{\omega}_{B/N}){}^{B}q^{N}
```

Here, the unadorned angular rate and moment in Euler's equation are expressed in body axes. The quaternion convention and kinematic matrix are defined in the [main README](../../README.md#attitude-model-and-frame-conventions).

| Simulation parameter | Value |
|---|---|
| Initial angular velocity | [0, 0.5, −0.2]ᵀ rad/s |
| Initial attitude | 90° about the y-axis |
| Duration / output samples | 1,200 s / 1,201 |
| Relative / absolute solver tolerance | 10⁻¹⁰ / 10⁻¹² |

### Conservation checks

The simulation plots angular velocity, quaternion components, rotational kinetic energy and angular momentum magnitude. For a torque-free rigid body, the latter two are conserved even though the body-frame angular momentum components can vary.

```math
T_{\mathrm{rot}}=\frac12\boldsymbol{\omega}^{T}J\boldsymbol{\omega},
\qquad \|{}_{B}\mathbf H\|_2=\|J\boldsymbol{\omega}\|_2
```

| Quantity | Recorded reference result |
|---|---:|
| Initial rotational kinetic energy | 758.4500 J |
| Initial angular momentum magnitude | 2891.5960 kg·m²/s |
| Maximum quaternion norm error | 7.280 × 10⁻¹⁰ |

The script also reports the maximum relative energy and momentum deviations as percentages. See the [verification record](../../verification/README.md) for reproduction commands and numerical checks.

## 2. Forced spinning-body response

[spinning_body_forced_response.m](spinning_body_forced_response.m) models an axisymmetric spacecraft with constant axial spin and a constant transverse body-fixed torque, representative of thrust misalignment. Its transverse rate equations are

```math
\dot\omega_1=\lambda\omega_2+\mu,\qquad
\dot\omega_2=-\lambda\omega_1
```

```math
\lambda=\frac{J_t-J_a}{J_t}\omega_s,\qquad
\mu=\frac{M_1}{J_t}
```

where Jₜ and Jₐ are the transverse and axial moments of inertia. For initially zero transverse rates, the analytical response is

```math
\omega_1(t)=\frac{\mu}{\lambda}\sin(\lambda t),\qquad
\omega_2(t)=\frac{\mu}{\lambda}\left(\cos(\lambda t)-1\right)
```

| Simulation parameter | Value |
|---|---:|
| Axial spin rate | 15 rad/s |
| λ | 14.25 rad/s |
| μ | 0.1875 rad/s² |
| Duration | 12 s |

The numerical model integrates these rate equations together with nonlinear 1-2-3 Euler-angle kinematics. It compares both transverse angular rates against their exact analytical solutions and the first two attitude angles against their analytical small-angle approximations. A second figure compares the trajectories in the θ₁–θ₂ plane, illustrating the approximate symmetry-axis motion.

## Scope and limitations

The transverse rate dynamics are already linear under the assumed symmetry and constant spin; the small-angle approximation concerns the attitude kinematics. The forced-response comparison is graphical and does not currently report quantitative trajectory error. Neither study includes attitude feedback control or flexible-body dynamics.
