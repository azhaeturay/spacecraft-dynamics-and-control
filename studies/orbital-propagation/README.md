# Orbital Propagation & LVLH Frame Verification

This study compares unperturbed Keplerian orbital propagation with numerical propagation including Earth's J2 gravitational perturbation. It also constructs the local-vertical/local-horizontal (LVLH) reference frame from simulated orbital states and verifies it against an analytical circular-orbit solution.

## Run the study

From the repository root, run in the MATLAB command window:

```matlab
setup_spacecraft();
compare_orbit_propagators
```

Requires MATLAB, Simulink and Aerospace Blockset with the Orbit Propagator dependencies installed. The driver configures [orbit_propagator.slx](../../models/orbit_propagator.slx), executes both propagation modes and exports three figures to `results/orbit_verification.pdf`. Model parameters are changed in memory, not saved.

## Simulation configuration

| Parameter | Value |
|---|---|
| Initial orbit | Circular, 500 km nominal altitude |
| Semi-major axis | 6,878.137 km |
| Inclination | 97.4° |
| Epoch | 21 June 2025, 12:00 UTC |
| Propagation duration | Five nominal orbital revolutions |
| Propagation modes | Unperturbed Kepler / numerical J2 |

## 1. Unperturbed orbital propagation

The Keplerian reference assumes central gravity. For a circular orbit of radius a, the analytical mean motion, orbital speed and period are

```math
n=\sqrt{\frac{\mu}{a^3}},\qquad
v=\sqrt{\frac{\mu}{a}},\qquad T=\frac{2\pi}{n}.
```

The script checks the constancy of radius and speed over five orbits, reports their maximum deviations from the initial values and compares the simulated mean motion with the analytical reference.

## 2. LVLH frame construction

The LVLH axes are constructed from the simulated inertial position and velocity. With N denoting the inertial frame and L the LVLH frame,

```math
{}_{N}\mathbf h={}_{N}\mathbf r\times{}_{N}\mathbf v
```

```math
{}_{N}\hat{\mathbf o}_3=-\frac{{}_{N}\mathbf r}{\|{}_{N}\mathbf r\|},\qquad
{}_{N}\hat{\mathbf o}_2=-\frac{{}_{N}\mathbf h}{\|{}_{N}\mathbf h\|},
\qquad
{}_{N}\hat{\mathbf o}_1={}_{N}\hat{\mathbf o}_2\times{}_{N}\hat{\mathbf o}_3.
```

The resulting axes point along track (for the circular reference), opposite the orbit normal, and toward nadir. Their transposes form the rows of the inertial-to-LVLH DCM:

```math
{}^{L}C^{N}=
\begin{bmatrix}
({}_{N}\hat{\mathbf o}_1)^T\\
({}_{N}\hat{\mathbf o}_2)^T\\
({}_{N}\hat{\mathbf o}_3)^T
\end{bmatrix}.
```

The driver verifies DCM orthonormality using the Frobenius norm of the departure of the DCM times its transpose from the identity. It also measures the relative rotation angle between the simulated and analytical LVLH frames at each output time.

## 3. J2 nodal precession

The numerical propagator includes the degree-2 zonal gravity perturbation. The ascending-node direction is reconstructed from the cross product of the inertial z-axis and the orbital angular momentum. The right ascension of the ascending node (RAAN) is unwrapped and a linear fit estimates its secular rate over five revolutions.

For a circular orbit, the first-order analytical secular prediction is

```math
\dot\Omega=-\frac32 J_2 n\left(\frac{R_E}{a}\right)^2\cos i.
```

The retrograde inclination produces a positive nodal rate. The numerical history contains short-period variations that the secular approximation does not model.

![Numerical J2 nodal precession versus first-order analytical prediction over five orbits](../../figures/j2_nodal_precession.png)

## Numerical verification

| Quantity | Recorded reference result |
|---|---:|
| Maximum unperturbed radius drift | 3.446 × 10⁻⁸ m |
| Maximum unperturbed speed drift | 5.002 × 10⁻¹¹ m/s |
| Maximum LVLH frame disagreement | 7.989 × 10⁻¹³° |
| Numerical RAAN rate | +0.991477 °/day |
| Analytical RAAN rate | +0.985384 °/day |
| Relative RAAN rate difference | 0.62% |

These results were recorded in MATLAB R2026a Update 5; see the [verification record](../../verification/README.md) for reproduction commands. The very small Keplerian drift and LVLH disagreement are consistency checks against an ideal circular reference, not measurements of real-world orbit prediction accuracy.

## Scope and limitations

The study isolates central gravity and J2. It does not model atmospheric drag, solar radiation pressure, third-body forces or higher-order gravity perturbations. The numerical J2 run disables Earth orientation corrections and external acceleration inputs. The short five-orbit fit is compared with a first-order secular approximation rather than an independent high-fidelity ephemeris.
