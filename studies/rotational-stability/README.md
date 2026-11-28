# Rotational stability with internal dissipation

Run `setup_spacecraft` and [dissipative_spin_stability.m](dissipative_spin_stability.m) in base MATLAB. The six states are spacecraft body rate $\omega$ and the spherical fuel slug’s relative angular rate $\sigma$. A viscous internal moment proportional to relative rate transfers angular momentum between the bodies. The inertia parameters are $J_1=2000$, $J_2=1500$, $J_3=1000$, and slug inertia $J_s=18$ kg·m².

The cyclic equations include $(J_1-J_s)\dot\omega_1=(J_2-J_3)\omega_2\omega_3+\mu\sigma_1$ and $\dot\sigma=-\dot\omega-(\mu/J_s)\sigma-\omega\times\sigma$. The nominal case plots total angular momentum magnitude $\lVert\mathrm{diag}(J_i)\omega+J_s\sigma\rVert$. The other runs perturb a maximum-inertia-axis spin and a minimum-inertia-axis spin over 2,000 s. Inspect the body and relative-rate histories for the different responses. Dissipation permits energy loss at conserved total angular momentum. The supplied study plots the rates and momentum magnitude.

In the nominal case the largest initial rate is about the minimum-inertia axis. At 2,000 s the largest body-rate component is about the maximum-inertia axis (−1.5000 rad/s). Its sign describes spin direction. Internal damping and the near-conservation of total angular momentum govern the shift in axis.
