# Gravity-gradient attitude response

Run `setup_spacecraft` and [compare_attitude_integrations.m](compare_attitude_integrations.m) from the command window. Requires Simulink, Aerospace Blockset, Aerospace Toolbox, Signal Processing Toolbox and Statistics and Machine Learning Toolbox. The driver runs the [orbit model](../../models/orbit_propagator.slx), builds the ECI position time series, then supplies it to the [attitude model](../../models/gravity_gradient_attitude.slx) and the MATLAB integrator.

With body-frame nadir $c_3=C_{BN}(-r_N/\lVert r_N\rVert)$, the applied moment is $M_g=(3\mu/\lVert r_N\rVert^3)c_3\times(Jc_3)$. Both implementations use the full constant inertia matrix. The orbit is prescribed with one-way orbit-to-attitude coupling. The 6DOF block’s translational outputs do not drive the orbit.

1. Disable the moment for one orbit. Check applied moment, angular momentum magnitude, rotational kinetic energy and quaternion norm. Compare angular rate with a separate torque-free `ode45` integration.
2. Set the initial LVLH-relative attitude to roll 5°, pitch −3°, yaw 4°, with zero LVLH-relative angular rate. Enable the moment and integrate through five revolutions.
3. Estimate pitch period from successive same-sign extrema. Compare with $2\pi/[n\sqrt{3(J_1-J_3)/J_2}]$ using principal moments matched to the original axes.
4. Evaluate the independent quaternion solution at the Simulink output times. Compute relative rotation angle from the skew part and trace of the DCM difference, and wrap Euler component differences to ±180°.

![Torque-free Simulink and ode45 invariant checks over one orbit](../../figures/torque_free_conservation.png)

The two integrations share inertia, initial conditions, orbit samples, and a torque law. Agreement checks implementation consistency. The largest inter-solver attitude difference in the R2026a run was 6.3363 × 10⁻⁵°. Both implementations model an idealized spacecraft.
