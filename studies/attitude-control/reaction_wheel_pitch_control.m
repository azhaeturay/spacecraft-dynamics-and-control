close all; clearvars; clc

%% Reaction-wheel pitch control

results_dir = setup_spacecraft();

% spacecraft parameters
J1 = 60;                  % roll inertia (kg*m^2)
J2 = 64;                  % pitch inertia (kg*m^2)
J3 = 6;                   % yaw inertia (kg*m^2)
n = 1.038e-3;              % orbital angular speed (rad/s)
K = 3*n^2*(J1-J3);        % gravity gradient stiffness (N*m/rad)
d2 = 1e-5;                % disturbance torque (N*m)
hLimit = 1;               % wheel momentum limit (N*m*s)

% desired closed-loop characteristics
wn = 0.01;                % natural frequency (rad/s)
zeta = 0.707;             % damping ratio

% compute PD controller gains
KP = J2*wn^2-K;
KD = 2*zeta*wn*J2;

% initial conditions
theta0 = deg2rad(2);      % initial pitch angle (rad)
thetaDot0 = 0;            % initial pitch rate (rad/s)
hs0 = 0;                  % initial wheel momentum (N*m*s)

initialState = [theta0; thetaDot0; hs0];

% simulation parameters
cycles = 5;
orbitPeriod = 2*pi/n;
t = linspace(0,cycles*orbitPeriod,10001);

% define closed-loop dynamics
f = @(t,x) pitch_dynamics(t,x,J2,K,KP,KD,d2);

% simulate closed-loop pitch response
options = odeset('RelTol',1e-9,'AbsTol',1e-11);
[t,x] = ode45(f,t,initialState,options);

% extract state histories
theta = x(:,1);
thetaDot = x(:,2);
hs = x(:,3);

% compute commanded wheel torque
u2 = KP*theta + KD*thetaDot;

%% plot simulation results

fig = figure('Color','k','Position',[100 100 900 850]);
tiledlayout(3,1);

% pitch angle response
nexttile;
plot(t/orbitPeriod,rad2deg(theta),'c','LineWidth',1.5);
hold on;
yline(rad2deg(d2/(K+KP)),'w--','Steady-State Error');

grid on;
xlabel('Time (orbits)');
ylabel('Pitch Angle (deg)');
title('Closed-Loop Pitch Response');
xlim([0 cycles]);

% commanded wheel torque
nexttile;
plot(t/orbitPeriod,u2,'g','LineWidth',1.5);

grid on;
xlabel('Time (orbits)');
ylabel('Wheel Torque (N\cdot m)');
title('Commanded Wheel Torque');
xlim([0 cycles]);

% wheel angular momentum
nexttile;
plot(t/orbitPeriod,hs,'m','LineWidth',1.5);

grid on;
xlabel('Time (orbits)');
ylabel('Wheel Momentum (N\cdot m\cdot s)');
title('Wheel Angular Momentum');
xlim([0 cycles]);

% format all axes
ax = findall(fig,'Type','axes');

for j = 1:numel(ax)
    set(ax(j),'Color','k','XColor','w','YColor','w');
    set(ax(j),'GridColor','w');
    set(get(ax(j),'Title'),'Color','w');
end

% export simulation results
exportgraphics(fig,fullfile(results_dir,'reaction_wheel_pitch_response.pdf'), ...
    'ContentType','vector','BackgroundColor','k');
exportgraphics(fig,fullfile(results_dir,'reaction_wheel_pitch_response.png'), ...
    'Resolution',180,'BackgroundColor','k');

%% report controller performance

% compute analytical steady-state values
thetaSS = d2/(K+KP);
uSS = KP*thetaSS;

% report controller gains
fprintf('Controller gains:\n');
fprintf('KP = %.8f N*m/rad\n',KP);
fprintf('KD = %.8f N*m*s/rad\n\n',KD);

% report steady-state pitch error
fprintf('Steady-state pitch error:\n');
fprintf('Analytical = %.6f deg\n',rad2deg(thetaSS));
fprintf('Simulated  = %.6f deg\n\n',rad2deg(theta(end)));

% report final wheel momentum
fprintf('Final wheel momentum = %.6f N*m*s\n\n',hs(end));

% determine time to reach wheel momentum limit
idx = find(abs(hs) >= hLimit,1,'first');

if ~isempty(idx)

    tLimit = t(idx);

    fprintf('Wheel momentum limit reached at:\n');
    fprintf('%.2f s\n',tLimit);
    fprintf('%.4f orbits\n',tLimit/orbitPeriod);

else

    % extrapolate using steady-state momentum accumulation
    hTarget = sign(uSS)*hLimit;
    tLimit = t(end)+(hTarget-hs(end))/uSS;

    fprintf('Wheel momentum limit not reached within 5 orbits.\n');
    fprintf('Estimated time to reach momentum limit:\n');
    fprintf('%.2f s\n',tLimit);
    fprintf('%.4f orbits\n',tLimit/orbitPeriod);

end

%% local dynamics function

function xdot = pitch_dynamics(~,x,J2,K,KP,KD,d2)

% extract states
theta = x(1);
thetaDot = x(2);

% PD control law
u2 = KP*theta + KD*thetaDot;

% pitch dynamics
thetaDDot = (-K*theta-u2+d2)/J2;

% wheel momentum dynamics
hsDot = u2;

% assemble state derivative
xdot = [thetaDot; thetaDDot; hsDot];

end
