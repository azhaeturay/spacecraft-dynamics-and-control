clear all; close all; clc

%% constant body-fixed torque of spinning spacecraft

% parameters
Jat = 0.5;
ws = 15; % rad/s
lambda = 14.25; % rad/s
mu = 0.1875; % rad/s^2
tspan = [0 12]; % s

% initial conditions
x0 = [0; 0; 0; 0; 0];

%% simulate nonlinear equations

% call ode45
[t, x] = ode45(@(t, x) spacecraftODE(t, x, lambda, mu, ws), tspan, x0);

% analytical solutions
omega1_a = (mu/lambda) * sin(lambda * t);
omega2_a = (mu/lambda) * (cos(lambda * t) - 1);
theta1_a = -(mu / (lambda * (lambda - ws))) * cos((lambda - ws) * t) - ...
           (mu / (lambda * ws)) * cos(ws * t) + mu / (lambda * (lambda ...
           - ws)) + mu / (lambda * ws);
theta2_a = (mu / (lambda * (lambda - ws))) * sin((lambda - ws) * t) - ...
           (mu / (lambda * ws)) * sin(ws * t);
theta3_a = ws * t;

% plot figures
figure('Theme','dark','Color', 'k');
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; % omega1 comparison

plot(t, x(:,1), 'c-', 'LineWidth', 1.5);
hold on;
plot(t, omega1_a, 'm--', 'LineWidth', 1.5);

set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_1 (rad/s)', 'Color', 'w');
title('\omega_1: numerical vs. analytical', 'Color', 'w');
legend('Numerical', 'Analytical', 'TextColor', 'w', 'Color', 'k');
grid on;
hold off;

nexttile; % omega2 comparison

plot(t, x(:,2), 'c-', 'LineWidth', 1.5);
hold on;
plot(t,omega2_a, 'm--', 'LineWidth', 1.5);

set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\omega_2 (rad/s)', 'Color', 'w');
title('\omega_2: numerical vs. analytical', 'Color', 'w');
legend('Numerical', 'Analytical', 'TextColor', 'w', 'Color', 'k');
grid on;
hold off;

nexttile; % theta1 comparison

plot(t, x(:,3), 'c-', 'LineWidth', 1.5);
hold on;
plot(t,theta1_a, 'm--', 'LineWidth', 1.5);

set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\theta_1 (rad)', 'Color', 'w');
title('\theta_1: numerical vs. analytical', 'Color', 'w');
legend('Numerical', 'Analytical', 'TextColor', 'w', 'Color', 'k');
grid on;
hold off;

nexttile; % theta2 comparison

plot(t, x(:,4), 'c-', 'LineWidth', 1.5);
hold on;
plot(t,theta2_a, 'm--', 'LineWidth', 1.5);

set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('Time (s)', 'Color', 'w');
ylabel('\theta_2 (rad)', 'Color', 'w');
title('\theta_2: numerical vs. analytical', 'Color', 'w');
legend('Numerical', 'Analytical', 'TextColor', 'w', 'Color', 'k');
grid on;
hold off;

%% plot paths of tip of axis of symmetry

figure('Theme','dark','Color', 'k');

plot(x(:,3), x(:,4), 'c-', 'LineWidth', 1.5);
hold on;
plot(theta1_a, theta2_a, 'm--', 'LineWidth', 1.5);

set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
xlabel('\theta_1 (rad)', 'Color', 'w');
ylabel('\theta_2 (rad)', 'Color', 'w');
title('Path of Tip of Axis of Symmetry', 'Color', 'w');
legend('Nonlinear', 'Linearized', 'TextColor', 'w', 'Color', 'k');

axis equal;
grid on;
hold off;


function dx = spacecraftODE(t, x, lambda, mu, ws)

% initialize state derivatives
dx = zeros(5,1);

% angular velocity derivatives
dx(1) = lambda * x(2) + mu;
dx(2) = -lambda * x(1);

% Euler angle derivatives
dx(3) = (x(1) * cos(x(5)) - x(2) * sin(x(5))) / cos(x(4));
dx(4) = x(1) * sin(x(5)) + x(2) * cos(x(5));
dx(5) = (-x(1) * cos(x(5)) + x(2) * sin(x(5))) * tan(x(4)) + ws;

end
