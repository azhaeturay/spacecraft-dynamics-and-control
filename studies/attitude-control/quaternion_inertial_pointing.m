close all; clearvars; clc

%% Quaternion feedback for inertial pointing

results_dir = setup_spacecraft();

% spacecraft parameters
J = diag([1500 1700 1400]);  % inertia matrix (kg*m^2)
n = 1.06e-3;                % orbital angular speed (rad/s)

% controller design
wn = 0.05;                  % natural frequency (rad/s)
zeta = 0.9;                 % damping ratio
k = 2*J(3,3)*wn^2;
C = 2*zeta*wn*J;

% gravity gradient disturbance amplitude
dAmp = (3/2)*n^2*(J(2,2)-J(1,1));

% initial conditions
e = [1; 1; 1]/sqrt(3);
q0 = [-e*sind(75); cosd(75)];
omega0 = zeros(3,1);

% simulation parameters
dt = 0.1;
t = (0:dt:600).';
options = odeset('RelTol',1e-9,'AbsTol',1e-11, ...
    'MaxStep',0.5);

% define simulation cases
cases = ["Unlimited"; "Torque Limited"; ...
         "Negative q0 With Sign"; "Negative q0 Without Sign"];

qInitial = [q0 q0 -q0 -q0];
useSign = [true true true false];
uLimit = [Inf 1 Inf Inf];

numCases = length(cases);

% initialize state and control histories
qHist = zeros(length(t),4,numCases);
omegaHist = zeros(length(t),3,numCases);
uHist = zeros(length(t),3,numCases);
phiHist = zeros(length(t),numCases);
rotationHist = zeros(length(t),numCases);

% initialize performance metrics
peakTorque = zeros(numCases,1);
settlingTime = nan(numCases,1);
totalRotation = zeros(numCases,1);

%% simulate all controller cases

for c = 1:numCases

    % initialize state vector
    initialState = [omega0; qInitial(:,c)];

    % define spacecraft dynamics
    f = @(t,x) spacecraft_dynamics(t,x,J,k,C,n, ...
        dAmp,useSign(c),uLimit(c));

    % simulate spacecraft response
    [~,x] = ode45(f,t,initialState,options);

    % extract state histories
    omega = x(:,1:3);
    q = x(:,4:7);

    % normalize quaternion history
    q = q./vecnorm(q,2,2);

    % compute control torque history
    u = zeros(length(t),3);

    for j = 1:length(t)

        u(j,:) = control_torque(q(j,:).', ...
            omega(j,:).',k,C,useSign(c),uLimit(c)).';

    end

    % compute physical attitude error magnitude
    phi = 2*acosd(min(abs(q(:,4)),1));

    % compute cumulative angular displacement
    rotation = cumtrapz(t,vecnorm(omega,2,2));

    % store simulation histories
    qHist(:,:,c) = q;
    omegaHist(:,:,c) = omega;
    uHist(:,:,c) = u;
    phiHist(:,c) = phi;
    rotationHist(:,c) = rotation;

    % compute peak control torque magnitude
    peakTorque(c) = max(vecnorm(u,2,2));

    % determine 2% settling time
    threshold = 0.02*phi(1);
    idx = find(phi > threshold,1,'last');

    if isempty(idx)
        settlingTime(c) = 0;
    elseif idx < length(t)
        settlingTime(c) = t(idx+1);
    end

    % compute total angular displacement
    totalRotation(c) = rotation(end);

end

%% plot individual controller responses

filenames = ["pointing_unlimited.pdf", ...
             "pointing_torque_limited.pdf", ...
             "pointing_negative_q_with_sign.pdf", ...
             "pointing_negative_q_without_sign.pdf"];

for c = 1:numCases

    fig = figure('Color','k','Position',[100 100 950 1000]);

    set(fig,'DefaultAxesColorOrder', ...
        [0.2 0.7 1;
         1 0.5 0.1;
         1 0.9 0.2;
         0.8 0.3 1]);

    tiledlayout(4,1);

    % quaternion components
    nexttile;
    plot(t,qHist(:,:,c),'LineWidth',1.5);
    grid on;
    xlabel('Time (s)');
    ylabel('Quaternion');
    title("Quaternion Response: " + cases(c));
    legend('q_1','q_2','q_3','q_4','Location','best');
    ylim([-1.1 1.1]);

    % angular velocity components
    nexttile;
    plot(t,rad2deg(omegaHist(:,:,c)),'LineWidth',1.5);
    grid on;
    xlabel('Time (s)');
    ylabel('Angular Velocity (deg/s)');
    title('Angular Velocity Response');
    legend('\omega_1','\omega_2','\omega_3', ...
        'Location','best');

    % control torque components
    nexttile;
    plot(t,uHist(:,:,c),'LineWidth',1.5);
    grid on;
    xlabel('Time (s)');
    ylabel('Control Torque (N\cdot m)');
    title('Control Torque Response');
    legend('u_1','u_2','u_3','Location','best');

    % physical attitude error
    nexttile;
    plot(t,phiHist(:,c),'c','LineWidth',1.5);
    hold on;
    yline(3,'w--','2% Threshold','LineWidth',1.2);
    grid on;
    xlabel('Time (s)');
    ylabel('Attitude Error (deg)');
    title('Physical Attitude Error');
    ylim([0 190]);

    % format and export figure
    format_axes(fig,t(end));

    exportgraphics(fig,fullfile(results_dir,filenames(c)), ...
        'ContentType','image','Resolution',300,'BackgroundColor','k');

end

%% compare unlimited and torque-limited responses

fig = figure('Color','k','Position',[100 100 900 650]);
tiledlayout(2,1);

% compare attitude errors
nexttile;
plot(t,phiHist(:,1),'c','LineWidth',1.5);
hold on;
plot(t,phiHist(:,2),'m--','LineWidth',1.5);
yline(3,'w:','2% Threshold','LineWidth',1.2, ...
    'HandleVisibility','off');

grid on;
xlabel('Time (s)');
ylabel('Attitude Error (deg)');
title('Effect of Actuator Saturation');
legend('Unlimited','Torque Limited','Location','best');

% compare control torque magnitudes
nexttile;
plot(t,vecnorm(uHist(:,:,1),2,2),'c','LineWidth',1.5);
hold on;
plot(t,vecnorm(uHist(:,:,2),2,2),'m--','LineWidth',1.5);
yline(1,'w:','Torque Limit','LineWidth',1.2, ...
    'HandleVisibility','off');

grid on;
xlabel('Time (s)');
ylabel('Torque Magnitude (N\cdot m)');
title('Control Torque Magnitude');
legend('Unlimited','Torque Limited','Location','best');

format_axes(fig,t(end));

exportgraphics(fig,fullfile(results_dir,'pointing_saturation_comparison.pdf'), ...
    'ContentType','image','Resolution',300,'BackgroundColor','k');
exportgraphics(fig,fullfile(results_dir,'pointing_saturation_comparison.png'), ...
    'Resolution',180,'BackgroundColor','k');

%% compare quaternion unwinding

fig = figure('Color','k','Position',[100 100 900 800]);
tiledlayout(3,1);

% compare scalar quaternion components
nexttile;
plot(t,qHist(:,4,3),'c','LineWidth',1.5);
hold on;
plot(t,qHist(:,4,4),'m--','LineWidth',1.5);
grid on;
xlabel('Time (s)');
ylabel('q_4');
title('Scalar Quaternion Component');
legend('With Sign','Without Sign','Location','best');

% compare physical attitude errors
nexttile;
plot(t,phiHist(:,3),'c','LineWidth',1.5);
hold on;
plot(t,phiHist(:,4),'m--','LineWidth',1.5);
grid on;
xlabel('Time (s)');
ylabel('Attitude Error (deg)');
title('Quaternion Unwinding');
legend('With Sign','Without Sign','Location','best');

% compare cumulative angular displacement
nexttile;
plot(t,rad2deg(rotationHist(:,3)),'c','LineWidth',1.5);
hold on;
plot(t,rad2deg(rotationHist(:,4)),'m--','LineWidth',1.5);
grid on;
xlabel('Time (s)');
ylabel('Total Rotation (deg)');
title('Cumulative Angular Displacement');
legend('With Sign','Without Sign','Location','best');

format_axes(fig,t(end));

exportgraphics(fig,fullfile(results_dir,'pointing_unwinding_comparison.pdf'), ...
    'ContentType','image','Resolution',300,'BackgroundColor','k');
exportgraphics(fig,fullfile(results_dir,'pointing_unwinding_comparison.png'), ...
    'Resolution',180,'BackgroundColor','k');

%% report simulation results

results = table(cases,peakTorque,settlingTime, ...
    totalRotation,rad2deg(totalRotation), ...
    'VariableNames',{'Controller', ...
                     'PeakTorque_Nm', ...
                     'SettlingTime_s', ...
                     'TotalRotation_rad', ...
                     'TotalRotation_deg'});

disp(results);

% compute additional rotation due to unwinding
extraRotation = totalRotation(4)-totalRotation(3);

fprintf('Additional rotation due to unwinding:\n');
fprintf('%.4f rad\n',extraRotation);
fprintf('%.4f deg\n',rad2deg(extraRotation));

%% local spacecraft dynamics function

function xdot = spacecraft_dynamics(t,x,J,k,C,n, ...
    dAmp,useSign,uLimit)

% extract states
omega = x(1:3);
q = x(4:7);
qv = q(1:3);
q4 = q(4);

% compute control and disturbance torques
u = control_torque(q,omega,k,C,useSign,uLimit);
d = [0; 0; dAmp*sin(2*n*t)];

% rotational dynamics
omegadot = J\(-cross(omega,J*omega)+u+d);

% quaternion kinematics
qvdot = 0.5*(q4*omega+cross(qv,omega));
q4dot = -0.5*qv.'*omega;

% assemble state derivative
xdot = [omegadot; qvdot; q4dot];

end

%% local control torque function

function u = control_torque(q,omega,k,C,useSign,uLimit)

% normalize quaternion
q = q/norm(q);
qv = q(1:3);
q4 = q(4);

% determine quaternion sign
s = 1;

if useSign && q4 < 0
    s = -1;
end

% quaternion feedback control law
u = -k*s*qv-C*omega;

% saturate control torque magnitude
if norm(u) > uLimit
    u = uLimit*u/norm(u);
end

end

%% local figure formatting function

function format_axes(fig,tFinal)

ax = findall(fig,'Type','axes');

for j = 1:numel(ax)

    set(ax(j),'Color','k','XColor','w','YColor','w');
    set(ax(j),'GridColor','w');
    set(get(ax(j),'Title'),'Color','w');
    xlim(ax(j),[0 tFinal]);

end

end
