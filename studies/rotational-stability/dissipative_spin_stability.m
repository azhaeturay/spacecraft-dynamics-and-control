close all; clearvars; clc

%% rigid spacecraft with a spherical dissipative fuel slug

% parameters
J1 = 2000;      % kg * m^2
J2 = 1500;      % kg * m^2
J3 = 1000;      % kg * m^2
J = 18;         % kg * m^2
mu = 30;        % N * m * s
tspan = [0 2000]; % s

% initial conditions
x0 = [0.1224; 0; 2.99; 0; 0; 0];

%% simulate the system

% solver tolerances
opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-11);

% call ode45
[t, x] = ode45(@(t, x) spacecraftFuelSlug(t, x, J1, J2, J3, J, mu), ...
               tspan, x0, opts);

H = sqrt((J1 * x(:,1) + J * x(:,4)).^2 + (J2 * x(:,2) + J * x(:,5)).^2 + ...
         (J3 * x(:,3) + J * x(:,6)).^2);

% final state
disp('Final state:')
disp(x(end,:))

% plot figures
figure('Theme','dark','Color', 'k');
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
sgtitle('Nominal spin with internal dissipation', 'Color', 'w');

nexttile; % omega1 
plot(t,x(:,1), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_1 (rad/s)', 'Color', 'w');
title('\omega_1 vs t', 'Color', 'w');
grid on;

nexttile; % omega2 
plot(t,x(:,2), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_2 (rad/s)', 'Color', 'w');
title('\omega_2 vs t', 'Color', 'w');
grid on;

nexttile; % omega3 
plot(t,x(:,3), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_3 (rad/s)', 'Color', 'w');
title('\omega_3 vs t', 'Color', 'w');
grid on;

nexttile; % sigma1
plot(t,x(:,4), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\sigma_1 (rad/s)', 'Color', 'w');
title('\sigma_1 vs t', 'Color', 'w');
grid on;

nexttile; % sigma2
plot(t,x(:,5), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\sigma_2 (rad/s)', 'Color', 'w');
title('\sigma_2 vs t', 'Color', 'w');
grid on;

nexttile; % sigma3
plot(t,x(:,6), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\sigma_3 (rad/s)', 'Color', 'w');
title('\sigma_3 vs t', 'Color', 'w');
grid on;

figure('Theme','dark','Color', 'k'); % H
plot(t,H,'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('Angular Momentum (N * m * s)', 'Color', 'w');
title('H vs t', 'Color', 'w');

%% show stability and instability

% stable equilibrium perturbation
x01 = [-1.5; 0.1; 0.1; 0; 0; 0];

% simulate the system
[t1, y] = ode45(@(t, x) spacecraftFuelSlug(t, x, J1, J2, J3, J, mu), ...
    tspan, x01, opts);

% plot figures
figure('Theme','dark','Color', 'k');
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
sgtitle('Stable Equilibrium', 'Color', 'w');

nexttile; % omega1 
plot(t1,y(:,1), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_1 (rad/s)', 'Color', 'w');
title('\omega_1 vs t', 'Color', 'w');
grid on;

nexttile; % omega2 
plot(t1,y(:,2), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_2 (rad/s)', 'Color', 'w');
title('\omega_2 vs t', 'Color', 'w');
grid on;

nexttile; % omega3 
plot(t1,y(:,3), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_3 (rad/s)', 'Color', 'w');
title('\omega_3 vs t', 'Color', 'w');
grid on;

nexttile; % sigma1
plot(t1,y(:,4), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\sigma_1 (rad/s)', 'Color', 'w');
title('\sigma_1 vs t', 'Color', 'w');
grid on;

nexttile; % sigma2
plot(t1,y(:,5), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\sigma_2 (rad/s)', 'Color', 'w');
title('\sigma_2 vs t', 'Color', 'w');
grid on;

nexttile; % sigma3
plot(t1,y(:,6), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\sigma_3 (rad/s)', 'Color', 'w');
title('\sigma_3 vs t', 'Color', 'w');
grid on;

% unstable equilibrium perturbation
x02 = [0.01; 0; 3; 0; 0; 0];

% simulate the system
[t2, z] = ode45(@(t, x) spacecraftFuelSlug(t, x, J1, J2, J3, J, mu), ...
    tspan, x02, opts);

% plot figures
figure('Theme','dark','Color', 'k');
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
sgtitle('Unstable Equilibrium', 'Color', 'w');

nexttile; % omega1 
plot(t2,z(:,1), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_1 (rad/s)', 'Color', 'w');
title('\omega_1 vs t', 'Color', 'w');
grid on;

nexttile; % omega2 
plot(t2,z(:,2), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_2 (rad/s)', 'Color', 'w');
title('\omega_2 vs t', 'Color', 'w');
grid on;

nexttile; % omega3 
plot(t2,z(:,3), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_3 (rad/s)', 'Color', 'w');
title('\omega_3 vs t', 'Color', 'w');
grid on;

nexttile; % sigma1
plot(t2,z(:,4), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\sigma_1 (rad/s)', 'Color', 'w');
title('\sigma_1 vs t', 'Color', 'w');
grid on;

nexttile; % sigma2
plot(t2,z(:,5), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\sigma_2 (rad/s)', 'Color', 'w');
title('\sigma_2 vs t', 'Color', 'w');
grid on;

nexttile; % sigma3
plot(t2,z(:,6), 'c-', 'LineWidth', 1.5);
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\sigma_3 (rad/s)', 'Color', 'w');
title('\sigma_3 vs t', 'Color', 'w');
grid on;

function dx = spacecraftFuelSlug(t, x, J1, J2, J3, J, mu)

% initialize state derivatives
dx = zeros(6, 1);

% angular velocity derivatives
dx(1) = ((J2 - J3) * x(2) * x(3) + mu * x(4)) / (J1 - J);
dx(2) = ((J3 - J1) * x(3) * x(1) + mu * x(5)) / (J2 - J);
dx(3) = ((J1 - J2) * x(1) * x(2) + mu * x(6)) / (J3 - J);


% relative rates derivatives
dx(4) = -dx(1) - (mu / J) * x(4) - x(2) * x(6) + x(3) * x(5);
dx(5) = -dx(2) - (mu / J) * x(5) - x(3) * x(4) + x(1) * x(6);
dx(6) = -dx(3) - (mu / J) * x(6) - x(1) * x(5) + x(2) * x(4);

end
