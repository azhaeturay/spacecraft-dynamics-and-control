%% gravity-gradient analysis and ode45 verification


%% complete simulation setup

clearvars; clc; close all;
results_dir = setup_spacecraft();
format long g

%% spacecraft and orbital parameters

J = [11.40  0.03 -0.05;
      0.03 13.70  0.02;
     -0.05  0.02  8.40];

mu = 3.986004418e14;
a = 6878137;
inc = deg2rad(97.4);
n = sqrt(mu/a^3);
T = 2*pi/n;

%% obtain the unperturbed orbit from the orbit propagator

orbit_model = 'orbit_propagator';
load_system(orbit_model);

% locate the Orbit Propagator block
blocks = find_system(orbit_model, ...
    'SearchDepth',1,'Type','Block');

prop_block = '';

for k = 1:numel(blocks)
    params = get_param(blocks{k},'DialogParameters');

    if isstruct(params) && isfield(params,'propagator')
        prop_block = blocks{k};
        break
    end
end

assert(~isempty(prop_block), ...
    'Orbit Propagator not found.');

% temporarily select unperturbed propagation
original_mode = get_param(prop_block,'propagator');

set_param(prop_block,'propagator','Kepler (unperturbed)');
set_param(orbit_model,'StopTime',num2str(5*T,16));

simOrbit = sim(orbit_model);

% restore the previous propagation method
set_param(prop_block,'propagator',original_mode);

% obtain position and time data
tK = simOrbit.r_eci.Time(:);
rK = squeeze(simOrbit.r_eci.Data);

assert(size(rK,2)==3);
assert(abs(norm(rK(1,:))-a) < 1, ...
    'Unexpected initial orbital radius.');

orbit_r_ts = timeseries(rK,tK);

%% configure the 6DOF model

model = 'gravity_gradient_attitude';
load_system(model);

% locate the gravity-gradient Gain block
gain_blocks = find_system(model, ...
    'SearchDepth',1,'BlockType','Gain');

assert(numel(gain_blocks)==1, ...
    'Expected exactly one gravity-gradient Gain block.');

gain_block = gain_blocks{1};

% locate the 6DOF block and inspect its inertia setting
dof_blocks = find_system(model, ...
    'SearchDepth',1,'Name','6DOF (Quaternion)');

assert(numel(dof_blocks)==1, ...
    'Expected exactly one 6DOF (Quaternion) block.');

inertia_setting = get_param(dof_blocks{1},'inertia');

fprintf('\n--- 6DOF model configuration ---\n');
fprintf('Inertia parameter expression: %s\n', ...
    inertia_setting);

% integration settings
set_param(model, ...
    'SolverType','Variable-step', ...
    'Solver','ode45', ...
    'RelTol','1e-9', ...
    'AbsTol','1e-12', ...
    'MaxStep','2');

%% torque-free simulation

eul0 = [0 0 0];
w0 = [0.02 0.10 -0.05];

% disable gravity-gradient torque for the torque-free case
set_param(gain_block,'Gain','0');

set_param(model,'StopTime',num2str(T,16));
simA = sim(model);


% extract angular rates, quaternion and applied moment
tA = simA.wB.Time(:);
wA = squeeze(simA.wB.Data);
qA = squeeze(simA.qB.Data);
MA = squeeze(simA.TgB.Data);

% ensure the moment data has N rows and 3 columns
if size(MA,1)==3 && size(MA,2)==numel(tA)
    MA = MA.';
end

assert(size(wA,2)==3);
assert(size(qA,2)==4);
assert(size(MA,2)==3);


% calculate conservation quantities
H_A = vecnorm(wA*J,2,2);
E_A = 0.5*sum((wA*J).*wA,2);
qnorm_A = vecnorm(qA,2,2);

% calculate relative conservation errors
H_drift = max(abs(H_A/H_A(1)-1));
E_drift = max(abs(E_A/E_A(1)-1));
q_drift = max(abs(qnorm_A-1));
max_moment = max(vecnorm(MA,2,2));

fprintf('\n--- torque-free conservation ---\n');
fprintf('Maximum applied moment: %.6e N*m\n',max_moment);
fprintf('Angular momentum relative drift: %.6e\n',H_drift);
fprintf('Kinetic energy relative drift: %.6e\n',E_drift);
fprintf('Quaternion norm drift: %.6e\n',q_drift);

%% independent torque-free ode45 diagnostic

% independently integrate Euler's torque-free equations
opts_TF = odeset('RelTol',1e-11,'AbsTol',1e-13);

rhs_TF = @(t,w) J\(-cross(w,J*w));

sol_TF = ode45(rhs_TF,[tA(1) tA(end)], ...
    [0.02;0.10;-0.05],opts_TF);

w_TF = deval(sol_TF,tA).';

% calculate independent conservation quantities
H_TF = vecnorm(w_TF*J,2,2);
E_TF = 0.5*sum((w_TF*J).*w_TF,2);

H_drift_TF = max(abs(H_TF/H_TF(1)-1));
E_drift_TF = max(abs(E_TF/E_TF(1)-1));

% compare angular rates
rate_error_TF = max(vecnorm(wA-w_TF,2,2));

fprintf('\n--- Independent torque-free diagnostic ---\n');
fprintf('ode45 angular momentum drift: %.6e\n',H_drift_TF);
fprintf('ode45 kinetic energy drift: %.6e\n',E_drift_TF);
fprintf('Maximum angular rate difference: %.6e rad/s\n', ...
    rate_error_TF);

if max_moment > 1e-12
    warning('Nonzero applied moment detected in the torque-free case.');
end

if H_drift > 1e-7 || E_drift > 1e-7
    warning(['Torque-free conservation drift exceeds ' ...
        'the verification threshold. Check the 6DOF inertia ' ...
        'and solver configuration.']);
end

%% figure: torque-free conservation

fA = figure('Theme','dark','Color','k','Position',[100 100 1000 850]);
tiledlayout(3,1,'TileSpacing','compact');

nexttile;
plot(tA/T,H_A/H_A(1)-1, ...
    'Color',[0 0.85 1],'LineWidth',1.4);
hold on;
plot(tA/T,H_TF/H_TF(1)-1,'--', ...
    'Color',[1 0.55 0.15],'LineWidth',1.4);
dark_axes(gca);
xlim([0 1]);
ylabel('Relative Drift','Color','w');
title('Angular Momentum Conservation','Color','w');
legend('6DOF','Independent ode45', ...
    'TextColor','w','Color','k','Location','best');

nexttile;
plot(tA/T,E_A/E_A(1)-1, ...
    'Color',[0 0.85 1],'LineWidth',1.4);
hold on;
plot(tA/T,E_TF/E_TF(1)-1,'--', ...
    'Color',[1 0.55 0.15],'LineWidth',1.4);
dark_axes(gca);
xlim([0 1]);
ylabel('Relative Drift','Color','w');
title('Rotational Kinetic Energy Conservation','Color','w');

nexttile;
plot(tA/T,qnorm_A-1, ...
    'Color',[0.35 1 0.45],'LineWidth',1.4);
dark_axes(gca);
xlim([0 1]);
xlabel('Time (orbits)','Color','w');
ylabel('Norm Error','Color','w');
title('Quaternion Norm Conservation','Color','w');

%% gravity-gradient initial conditions

% initial inertial-to-LVLH DCM
C_LN0 = [0 cos(inc) sin(inc);
         0 sin(inc) -cos(inc);
        -1 0 0];

% body attitude relative to LVLH
C_BL0 = angle2dcm(deg2rad(4), ...
    deg2rad(-3),deg2rad(5),'ZYX');

% body attitude relative to inertial frame
C_BN0 = C_BL0*C_LN0;

% convert to initial Euler orientation
[yaw0,pitch0,roll0] = dcm2angle(C_BN0,'ZYX');
eul0 = [roll0 pitch0 yaw0];

% initial inertial body rate for zero LVLH-relative rate
w0 = (-n*C_BL0*[0;1;0]).';

% enable gravity-gradient torque for the libration case
set_param(gain_block,'Gain','1');

% run five-orbit simulation
set_param(model,'StopTime',num2str(5*T,16));
simB = sim(model);



%% orbital parameters and simulation results

mu = 3.986004418e14;
a = 6878137;
inc = deg2rad(97.4);
n = sqrt(mu/a^3);
T = 2*pi/n;

tB = simB.CBN.Time(:);
Cdata = squeeze(simB.CBN.Data);
N = numel(tB);

% arrange the logged DCMs as 3x3xN
if isequal(size(Cdata),[3 3 N])
    CBN_sim = Cdata;
elseif isequal(size(Cdata),[N 3 3])
    CBN_sim = permute(Cdata,[2 3 1]);
else
    error('Unexpected CBN data dimensions.');
end

%% extract Euler angles relative to LVLH

theta_sim = zeros(N,3);

for k = 1:N

    % analytical orbital position and velocity directions
    u = n*tB(k);

    rhat = [cos(u);
            sin(u)*cos(inc);
            sin(u)*sin(inc)];

    vhat = [-sin(u);
             cos(u)*cos(inc);
             cos(u)*sin(inc)];

    hhat = cross(rhat,vhat);

    % inertial-to-LVLH DCM
    C_LN = [vhat.';
           -hhat.';
           -rhat.'];

    % LVLH-to-body DCM
    C_BL = CBN_sim(:,:,k)*C_LN.';

    [yaw,pitch,roll] = dcm2angle(C_BL,'ZYX');

    theta_sim(k,:) = rad2deg([roll pitch yaw]);

end

max_angles = max(abs(theta_sim),[],1);

fprintf('\n--- gravity-gradient response ---\n');
fprintf('Initial roll: %.6f deg\n',theta_sim(1,1));
fprintf('Initial pitch: %.6f deg\n',theta_sim(1,2));
fprintf('Initial yaw: %.6f deg\n',theta_sim(1,3));

fprintf('Maximum absolute roll: %.6f deg\n',max_angles(1));
fprintf('Maximum absolute pitch: %.6f deg\n',max_angles(2));
fprintf('Maximum absolute yaw: %.6f deg\n',max_angles(3));

%% pitch libration period

% obtain principal moments from the inertia matrix
moments = eig(J);

[~,i1] = min(abs(moments-J(1,1)));
[~,i2] = min(abs(moments-J(2,2)));
[~,i3] = min(abs(moments-J(3,3)));

J1 = moments(i1);
J2 = moments(i2);
J3 = moments(i3);

% small-angle prediction
omega_p = n*sqrt(3*(J1-J3)/J2);
T_pitch_analytical = 2*pi/omega_p/60;

pitch_signal = theta_sim(:,2);
t_minutes = tB/60;

% identify prominent maxima and minima
prom = max(0.05,0.03*range(pitch_signal));

[pks_pos,loc_pos] = findpeaks(pitch_signal,t_minutes, ...
    'MinPeakProminence',prom, ...
    'MinPeakDistance',40);

[pks_neg,loc_neg] = findpeaks(-pitch_signal,t_minutes, ...
    'MinPeakProminence',prom, ...
    'MinPeakDistance',40);

% use the sequence containing more reliable extrema
if numel(loc_pos) >= numel(loc_neg)
    peak_times = loc_pos;
    peak_values = pks_pos;
else
    peak_times = loc_neg;
    peak_values = -pks_neg;
end

if numel(peak_times) >= 2
    T_pitch_sim = mean(diff(peak_times));
else
    T_pitch_sim = NaN;
    warning('Insufficient pitch peaks for a reliable period.');
end

fprintf('\n--- pitch libration ---\n');
fprintf('Analytical period: %.6f min\n',T_pitch_analytical);
fprintf('Simulated period: %.6f min\n',T_pitch_sim);
fprintf('Number of detected extrema: %d\n',numel(peak_times));

if isfinite(T_pitch_sim)
    fprintf('Period difference: %.4f %%\n', ...
        100*abs(T_pitch_sim-T_pitch_analytical)/T_pitch_analytical);
end

%% independent ode45 integration

% initial quaternion in scalar-last order
q_sf0 = dcm2quat(C_BN0);
q_sl0 = [q_sf0(2:4),q_sf0(1)].';

% state vector: [angular velocity; scalar-last quaternion]
x0 = [w0(:);q_sl0];

% use the same sampled orbit as the Simulink model
t_orbit = orbit_r_ts.Time(:);
r_orbit = orbit_r_ts.Data;

opts = odeset('RelTol',1e-9,'AbsTol',1e-12);

rhs = @(t,x) attitude_rhs(t,x,J,mu,t_orbit,r_orbit);

% integrate once and evaluate at the Simulink output times
sol = ode45(rhs,[tB(1) tB(end)],x0,opts);
x_ode = deval(sol,tB).';

theta_ode = zeros(N,3);
angle_error = zeros(N,1);

for k = 1:N

    % convert scalar-last quaternion to toolbox order
    q_sl = x_ode(k,4:7);
    q_sf = [q_sl(4),q_sl(1:3)];

    C_BN_ode = quat2dcm(q_sf);

    u = n*tB(k);

    rhat = [cos(u);
            sin(u)*cos(inc);
            sin(u)*sin(inc)];

    vhat = [-sin(u);
             cos(u)*cos(inc);
             cos(u)*sin(inc)];

    hhat = cross(rhat,vhat);
    C_LN = [vhat.';-hhat.';-rhat.'];

    % extract independent LVLH Euler angles
    C_BL_ode = C_BN_ode*C_LN.';

    [yaw,pitch,roll] = dcm2angle(C_BL_ode,'ZYX');
    theta_ode(k,:) = rad2deg([roll pitch yaw]);

    % relative attitude error between the two methods
    R_diff = CBN_sim(:,:,k)*C_BN_ode.';

    skew_vec = [R_diff(3,2)-R_diff(2,3);
                R_diff(1,3)-R_diff(3,1);
                R_diff(2,1)-R_diff(1,2)];

    s = norm(skew_vec)/2;
    c = (trace(R_diff)-1)/2;

    angle_error(k) = atan2d(s,c);

end

% wrapped Euler angle differences
euler_diff = mod(theta_sim-theta_ode+180,360)-180;

fprintf('\n--- ode45 cross-check ---\n');
fprintf('Initial attitude difference: %.6e deg\n',angle_error(1));
fprintf('Maximum attitude difference: %.6e deg\n', ...
    max(angle_error));
fprintf('Maximum Euler component difference: %.6e deg\n', ...
    max(abs(euler_diff),[],'all'));

% the small difference between Simulink and ode45 aligns
% with that expected from numerical integration tolerances,
% orbital position interpolation, and quaternion/frame
% conversion operations. since the orbit is prescribed,
% translational coupling is not included in either model

%% figure 1: gravity-gradient attitude response

f1 = figure('Theme','dark','Color','k','Position',[100 100 1000 600]);

colors = [0 0.85 1;
          1 0.5 0.15;
          0.3 1 0.45];

hold on;

for j = 1:3
    plot(tB/T,theta_sim(:,j), ...
        'Color',colors(j,:),'LineWidth',1.5);
end

dark_axes(gca);
xlim([0 5]);
xlabel('Time (orbits)','Color','w');
ylabel('Euler Angle (deg)','Color','w');
title('Gravity-Gradient Attitude Response','Color','w');
legend('Roll','Pitch','Yaw', ...
    'TextColor','w','Color','k','Location','best');

%% figure 2: pitch libration period

f2 = figure('Theme','dark','Color','k','Position',[100 100 1000 560]);

plot(t_minutes,pitch_signal, ...
    'Color',[0 0.85 1],'LineWidth',1.5);
hold on;

plot(peak_times,peak_values,'o', ...
    'Color',[1 0.55 0.15], ...
    'MarkerFaceColor',[1 0.55 0.15]);

dark_axes(gca);
xlim([0 5*T/60]);
xlabel('Time (min)','Color','w');
ylabel('Pitch Angle (deg)','Color','w');
title('Pitch Libration and Detected Extrema','Color','w');
legend('Pitch','Detected extrema', ...
    'TextColor','w','Color','k','Location','best');

%% figure 3: Simulink and ode45 comparison

f3 = figure('Theme','dark','Color','k','Position',[100 100 1100 650]);

hold on;

for j = 1:3
    plot(tB/T,theta_sim(:,j), ...
        'Color',colors(j,:),'LineWidth',1.5);

    plot(tB/T,theta_ode(:,j),'--', ...
        'Color',colors(j,:),'LineWidth',1.1);
end

dark_axes(gca);
xlim([0 5]);
xlabel('Time (orbits)','Color','w');
ylabel('Euler Angle (deg)','Color','w');
title('Simulink vs. Independent ode45','Color','w');

legend('Roll - Simulink','Roll - ode45', ...
       'Pitch - Simulink','Pitch - ode45', ...
       'Yaw - Simulink','Yaw - ode45', ...
       'TextColor','w','Color','k','Location','best');


%% export figures

pdf_file = fullfile(results_dir,'gravity_gradient_verification.pdf');

% torque-free conservation
exportgraphics(fA,pdf_file, ...
    'ContentType','vector','BackgroundColor','black');

% gravity-gradient attitude response
exportgraphics(f1,pdf_file, ...
    'ContentType','vector','BackgroundColor','black', ...
    'Append',true);

% pitch libration
exportgraphics(f2,pdf_file, ...
    'ContentType','vector','BackgroundColor','black', ...
    'Append',true);

% independent ode45 comparison
exportgraphics(f3,pdf_file, ...
    'ContentType','vector','BackgroundColor','black', ...
    'Append',true);


%% local helper functions

function dx = attitude_rhs(t,x,J,mu,t_orbit,r_orbit)

    % angular velocity and scalar-last quaternion
    w = x(1:3);
    q = x(4:7);

    % interpolate the same orbit used in Simulink
    rN = interp1(t_orbit,r_orbit,t,'linear','extrap').';
    rmag = norm(rN);

    % convert quaternion ordering for the toolbox
    q_sf = [q(4),q(1:3).'];
    C_BN = quat2dcm(q_sf);

    % gravity-gradient torque
    c3 = C_BN*(-rN/rmag);
    Tg = (3*mu/rmag^3)*cross(c3,J*c3);

    % rigid-body rotational dynamics
    wdot = J\(-cross(w,J*w)+Tg);

    wx = w(1);
    wy = w(2);
    wz = w(3);

    % quaternion kinematics in scalar-last order
    Omega = [0 wz -wy wx;
            -wz 0 wx wy;
             wy -wx 0 wz;
            -wx -wy -wz 0];

    qdot = 0.5*Omega*q;

    dx = [wdot;qdot];

end

function dark_axes(ax)
    set(ax,'Color','k', ...
        'XColor','w', ...
        'YColor','w', ...
        'GridColor',[0.5 0.5 0.5], ...
        'FontSize',11);
    grid(ax,'on');
end
