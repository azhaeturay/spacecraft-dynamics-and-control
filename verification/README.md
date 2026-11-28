# Verification record

All nine MATLAB study drivers and the attitude utility test ran on November 26, 2026, in MATLAB R2026a Update 5 on Apple silicon. The gravity-gradient driver compiled and simulated both checked-in Simulink models. The environment driver selected WMM2025. The results below describe those configurations and initial conditions.

## Reference results

| Check | Quantity compared | Observed result |
|---|---|---:|
| Quaternion conversion | Frobenius distance from the reconstructed DCM to the input DCM | 4.7103 × 10⁻¹⁶ |
| Full-tensor torque-free body, 1,200 s | Initial energy and angular momentum magnitude | 758.4500 J and 2891.5960 kg·m²/s |
| Same body | Maximum unit-quaternion norm deviation | 7.280 × 10⁻¹⁰ |
| Unperturbed orbit, five revolutions | Maximum change from initial radius and speed | 3.446 × 10⁻⁸ m and 5.002 × 10⁻¹¹ m/s |
| LVLH triad | Largest relative rotation from the analytical circular-orbit frame | 7.989 × 10⁻¹³° |
| J2 precession | Slope fitted over five orbits and first-order secular rate | +0.991477 and +0.985384 °/day |
| 6DOF torque-free control run, one revolution | Maximum relative momentum and rotational energy drift | 2.902 × 10⁻¹⁰ and 6.903 × 10⁻¹⁰ |
| Same run, torque disabled | Maximum applied moment and quaternion norm departure | 0 N·m and 2.220 × 10⁻¹⁶ |
| Gravity gradient, five revolutions | Maximum relative rotation between Simulink and independent MATLAB attitudes | 6.3363 × 10⁻⁵° |
| Pitch libration | Period from four detected extrema and the small-angle prediction | 117.0556 and 116.7115 min |

The composition and full-tensor torque-free outputs agree with the original calculations at the displayed precision. The checked-in orbit and gravity-gradient plots come from the original MATLAB figure exports. The corresponding numerical values above are fresh run outputs. The J2 fit includes short-period motion and covers five revolutions. Angular momentum and energy drift here refer to the torque-free tests. The torque-enabled attitude exchanges angular momentum with its prescribed gravitational environment.

## Reproduce the checks

Start in the repository root with a fresh MATLAB session. Run the following blocks separately in the command window. Study scripts reset the workspace and figures. The assertions below use tolerances appropriate to these specific reference runs.

```matlab
setup_spacecraft();
test_attitude_utilities
main
assert(abs(Trot(1) - 758.45) < 1e-6)
assert(max(abs(qnorm - 1)) < 1e-8)
```

```matlab
compare_orbit_propagators
assert(radius_drift/a < 1e-10 && speed_drift/v_ref < 1e-10)
assert(abs(rate_sim_degday-rate_analytic_degday) < 0.02)
```

```matlab
compare_attitude_integrations
assert(max_moment < 1e-12 && H_drift < 1e-7 && E_drift < 1e-7)
assert(q_drift < 1e-10 && max(angle_error) < 1e-3)
assert(isfinite(T_pitch_sim) && abs(T_pitch_sim/T_pitch_analytical-1) < 0.01)
```

The attitude comparison uses the same ECI position time series, inertia, and initial conditions in both solvers. The angular difference comes from the relative DCM at matched times. This comparison can reveal sign, frame, quaternion-ordering, or implementation errors. A shared modeling assumption can pass both implementations. The remaining studies have their commands and model assumptions in the [study index](../README.md#engineering-studies).
