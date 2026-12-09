# Verification record

All 13 study drivers and the attitude utility test ran on December 8, 2026, in MATLAB R2026a Update 5 on Apple silicon. The torque-free rigid-body driver ran via `main`. The gravity-gradient driver compiled and simulated both Simulink models in `models/`, and the environment driver selected WMM2025. The results describe the supplied configurations and initial conditions.

## Reference results

| Check | Quantity compared | Observed result |
|---|---|---:|
| Quaternion conversion | Frobenius distance from the reconstructed DCM to the input DCM | 3.0657 × 10⁻¹⁶ |
| Full-tensor torque-free body, 1,200 s | Initial energy and angular momentum magnitude | 758.4500 J and 2891.5960 kg·m²/s |
| Same body | Maximum unit-quaternion norm deviation | 7.280 × 10⁻¹⁰ |
| Unperturbed orbit, five revolutions | Maximum change from initial radius and speed | 3.446 × 10⁻⁸ m and 5.002 × 10⁻¹¹ m/s |
| LVLH triad | Largest relative rotation from the analytical circular-orbit frame | 7.989 × 10⁻¹³° |
| J2 precession | Slope fitted over five orbits and first-order secular rate | +0.991477 and +0.985384 °/day |
| 6DOF torque-free control run, one revolution | Maximum relative momentum and rotational energy drift | 2.902 × 10⁻¹⁰ and 6.903 × 10⁻¹⁰ |
| Same run, torque disabled | Maximum applied moment and quaternion norm departure | 0 N·m and 2.220 × 10⁻¹⁶ |
| Gravity gradient, five revolutions | Maximum relative rotation between Simulink and independent MATLAB attitudes | 6.3363 × 10⁻⁵° |
| Pitch libration | Period from four detected extrema and the small-angle prediction | 117.0556 and 116.7115 min |

The full-tensor torque-free outputs match the reference run to the displayed precision. The shared DCM conversion helper normalizes the quaternion, yielding a round-trip error of 3.0657 × 10⁻¹⁶ compared with 4.7103 × 10⁻¹⁶ in the reference run. The orbit and gravity-gradient plots are MATLAB figure exports from the reference simulations. The J2 fit includes short-period motion and covers five revolutions. Angular momentum and energy drift here refer to the torque-free tests. The torque-enabled attitude exchanges angular momentum with its prescribed gravitational environment.

## Attitude control and magnetic disturbance checks

Each of the four reference drivers ran separately with its own helper functions. The corresponding repository drivers were compared with those runs on their native time grids. All 30 arrays or scalars matched exactly, with identical dimensions and maximum absolute differences of zero. Repeating the comparisons with the B-dot random number generator set to `rng(1,'twister')` confirmed the same agreement, including the body-rate, quaternion, and commanded-dipole histories.

| Study | Outputs compared with the reference run | Recorded result |
|---|---|---|
| [Quaternion inertial pointing](../studies/attitude-control/README.md#quaternion-inertial-pointing) | Time, quaternion, body rates, torque, attitude error, cumulative rotation, and four reported metrics | 1 N·m peak with saturation. Settling changes from 124.7 to 150.1 s. Fixed-sign feedback adds 60.5021° for the opposite initial quaternion. |
| [Magnetic B-dot detumbling](../studies/attitude-control/README.md#magnetic-b-dot-detumbling) | Time, quaternion, body rates, rate magnitude, commanded dipole, first crossing, and final rate across four cases | The tested gain of 10⁵ first reaches 0.5°/s in 17.2833 min, stays below it through the last sample, and ends at 0.142815°/s. |
| [Reaction-wheel pitch control](../studies/attitude-control/README.md#reaction-wheel-pitch-control) | Time, pitch, pitch rate, wheel torque and momentum, gains, steady-state pitch, and time-to-limit estimate | Analytical and simulated pitch round to 0.089525°. Momentum is 0.293581 N·m·s after five orbits. Projected limit is 16.9974 orbits. |
| [Residual magnetic disturbance](../studies/environmental-modeling/README.md#4-residual-magnetic-disturbance-torque) | Time, body-frame fields and torques across all inclinations, and peak torque | Peak torques are 34.597, 65.005, and 71.766 μN·m at 0°, 45°, and 90°. |

Executed assertions also check the pointing torque cap, physical-error equality under antipodal initial quaternions with sign-aware feedback, the magnetic dipole bounds and quaternion norms, and the pitch equilibrium and momentum threshold. Utility checks exercise passive rotation composition, both quaternion signs, the cross-product matrix, and the shared field at two orbital phases. The equations, units, and frame descriptions were separately checked against the implementations. These are numerical consistency and reference-case checks for the idealized models.

To verify sustained B-dot detumbling time, an independent check recomputed the rate magnitude from the reference body-rate histories and found the earliest sample for which that rate and all subsequent sampled rates were strictly below 0.5°/s. The times matched the driver's last-threshold-violation calculation at **98.6583, 222.9750, 17.2833, and 90.2500 min**, in the order of the controller table. The last output is at **17,214 s (286.90 min)**, and the result covers sampled values on this finite grid.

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

```matlab
quaternion_inertial_pointing
assert(max(vecnorm(uHist(:,:,2),2,2)) <= 1+1e-12)
assert(max(abs(phiHist(:,1)-phiHist(:,3))) < 1e-10)
assert(abs(rad2deg(extraRotation)-60.5021) < 1e-3)

magnetic_bdot_detumbling
assert(max(abs(mHist),[],'all') <= mmax)
assert(max(abs(vecnorm(qHist)-1),[],'all') < 1e-12)
assert(abs(detumbleTime(3)-17.2833333333) < 1e-8)
assert(t(end) == 17214)
assert(max(abs(60*sustainedBelowTime-[5919.5;13378.5;1037;5415])) < 1e-9)
remainingPeak = flip(cummax(flip(omegaMag,2),2),2);
for c = 1:numel(sustainedBelowTime)
    first = find(remainingPeak(c,:) < rateThreshold,1,'first');
    assert(~isempty(first) && abs(sustainedBelowTime(c)-t(first)/60) < 1e-10)
end

reaction_wheel_pitch_control
assert(abs(theta(end)-thetaSS) < 1e-10)
assert(max(abs(hs)) < hLimit && tLimit > t(end))

residual_magnetic_disturbance
assert(max(abs(1e6*Tpeak-[34.597 65.005 71.766])) < 1e-3)
```

The detumbling driver sets both the seed and generator explicitly. The Simulink drivers leave modified settings in memory. Close the models without saving to return to the saved configurations.

The attitude comparison uses the same ECI position time series, inertia, and initial conditions in both solvers. The angular difference comes from the relative DCM at matched times. This comparison can reveal sign, frame, quaternion-ordering, or implementation errors. A shared modeling assumption can pass both implementations. The remaining studies have their commands and model assumptions in the [study index](../README.md#engineering-studies).
