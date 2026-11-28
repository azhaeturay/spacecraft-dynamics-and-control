clear; clc; close all;

% inertia matrix (kg*m^2)
J = [6400, -76.4, -25.6;
     -76.4, 4730, -40;
     -25.6, -40, 8160];

% external torque (N*m)
M = [0; 0; 0];

% initial angular velocity (rad/s)
omega0 = [0; 0.5; -0.2];

% initial quaternion
q0 = [0; sqrt(2)/2; 0; sqrt(2)/2];

% initial state vector
y0 = [omega0; q0];

% time interval: 0 to 20 minutes (seconds)
tspan = linspace(0, 1200, 1201);

% solve using ode45
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);

[t, y] = ode45(@(t,y) spacecraftODE(t,y,J,M), ...
               tspan, y0, opts);

% extract angular velocity and quaternion components
omega = y(:,1:3);
q = y(:,4:7);

%% time history plots

% angular velocity components
figure('Theme','dark','Color','k');
plot(t/60, omega(:,1), 'LineWidth', 1.5); hold on;
plot(t/60, omega(:,2), 'LineWidth', 1.5);
plot(t/60, omega(:,3), 'LineWidth', 1.5);
grid on;
xlabel('Time (min)');
ylabel('Angular Velocity (rad/s)');
title('Spacecraft Angular Velocity Components');
legend('\omega_1','\omega_2','\omega_3', ...
       'Location','best');

% quaternion components
figure('Theme','dark','Color','k');
plot(t/60, q(:,1), 'LineWidth', 1.5); hold on;
plot(t/60, q(:,2), 'LineWidth', 1.5);
plot(t/60, q(:,3), 'LineWidth', 1.5);
plot(t/60, q(:,4), 'LineWidth', 1.5);
grid on;
xlabel('Time (min)');
ylabel('Quaternion Components');
title('Spacecraft Quaternion Time History');
legend('q_1','q_2','q_3','q_4', ...
       'Location','best');

%% energy and angular momentum

% angular momentum vector at each time step
Hvec = (J * omega')';

% rotational kinetic energy
Trot = 0.5 * sum(omega .* Hvec, 2);

% angular momentum magnitude
Hmag = sqrt(sum(Hvec.^2, 2));

% plot rotational kinetic energy
figure('Theme','dark','Color','k');
subplot(2,1,1);
plot(t/60, Trot, 'LineWidth', 1.5);
grid on;
xlabel('Time (min)');
ylabel('T_{rot} (J)');
title('Rotational Kinetic Energy');

% plot angular momentum magnitude
subplot(2,1,2);
plot(t/60, Hmag, 'LineWidth', 1.5);
grid on;
xlabel('Time (min)');
ylabel('H (kg*m^2/s)');
title('Angular Momentum Magnitude');

% calculate maximum relative deviations
T_error = max(abs(Trot - Trot(1))) / Trot(1) * 100;
H_error = max(abs(Hmag - Hmag(1))) / Hmag(1) * 100;

fprintf('Initial rotational kinetic energy: %.4f J\n', ...
        Trot(1));
fprintf('Initial angular momentum magnitude: %.4f kg*m^2/s\n', ...
        Hmag(1));
fprintf('Maximum energy deviation: %.8f %%\n', T_error);
fprintf('Maximum momentum deviation: %.8f %%\n', H_error);

% check quaternion norm
qnorm = sqrt(sum(q.^2, 2));
fprintf('Maximum quaternion norm error: %.3e\n', ...
        max(abs(qnorm - 1)));

%% spacecraft differential equations

function dydt = spacecraftODE(~, y, J, M)

    % extract states
    w = y(1:3);
    q = y(4:7);

    % rotational dynamics
    wdot = J \ (M - cross(w, J*w));

    % angular velocity components
    w1 = w(1);
    w2 = w(2);
    w3 = w(3);

    % quaternion kinematics matrix
    Omega = [0,   w3, -w2,  w1;
            -w3,  0,   w1,  w2;
             w2, -w1,  0,   w3;
            -w1, -w2, -w3,  0];

    % quaternion derivative
    qdot = 0.5 * Omega * q;

    % combined state derivative
    dydt = [wdot; qdot];

end
