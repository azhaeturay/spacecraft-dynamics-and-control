%% orbit propagation with the aerospace blockset

clear; clc; close all;
results_dir = setup_spacecraft();
format long g

%% orbital parameters

mu = 3.986004418e14;       % gravitational parameter (m^3/s^2)
RE = 6378.137e3;           % Earth radius (m)
a = RE + 500e3;            % semi-major axis (m)
inc = deg2rad(97.4);       % inclination (rad)
J2 = 1.0826e-3;            % second zonal harmonic
omega_E = 7.292115e-5;     % Earth rotation rate (rad/s)

n = sqrt(mu/a^3);          % mean motion (rad/s)
T = 2*pi/n;                % orbital period (s)
v_ref = sqrt(mu/a);        % circular orbit speed (m/s)

%% run the Simulink propagator in both modes

model = 'orbit_propagator';
load_system(model);

% find the orbit propagator block
blocks = find_system(model,'SearchDepth',1,'Type','Block');
prop_block = '';

for k = 1:numel(blocks)
    try
        params = get_param(blocks{k},'DialogParameters');
        if isstruct(params) && isfield(params,'propagator')
            prop_block = blocks{k};
            break
        end
    catch
    end
end

assert(~isempty(prop_block), ...
    'Orbit Propagator block not found in the model.');

% set initial orbital elements and epoch
set_param(prop_block, ...
    'stateFormatKep','Orbital elements', ...
    'orbitType','Keplerian', ...
    'semiMajorAxis','6878137', ...
    'eccentricity','0', ...
    'inclination','97.4', ...
    'raan','0', ...
    'argPeriapsis','0', ...
    'trueAnomaly','0', ...
    'startDate','juliandate(2025,6,21,12,0,0)');

set_param(model,'StopTime',num2str(5*T,16));

% simulate unperturbed orbit
set_param(prop_block,'propagator','Kepler (unperturbed)');
simKepler = sim(model);

tK = simKepler.r_eci.Time;
rK = simKepler.r_eci.Data;
vK = simKepler.v_eci.Data;

% simulate orbit including J2
set_param(prop_block,'propagator','Numerical (high precision)');

set_param(prop_block, ...
    'centralBody','Earth', ...
    'gravityModel','Oblate ellipsoid (J2)', ...
    'outportFrame','ICRF', ...
    'accelIn','off', ...
    'useEOPs','off');

simJ2 = sim(model);

tJ = simJ2.r_eci.Time;
rJ = simJ2.r_eci.Data;
vJ = simJ2.v_eci.Data;


%% orbit propagation verification

rmag = vecnorm(rK,2,2);
vmag = vecnorm(vK,2,2);

% deviations from the initial radius and speed
radius_drift = max(abs(rmag-rmag(1)));
speed_drift = max(abs(vmag-vmag(1)));

% estimate mean motion from the simulated circular orbit
n_sim = mean(vmag./rmag);

fprintf('\n--- orbit propagation ---\n');
fprintf('Analytical orbital radius: %.6f km\n',a/1e3);
fprintf('Analytical orbital speed: %.6f km/s\n',v_ref/1e3);
fprintf('Orbital period: %.6f min\n',T/60);
fprintf('Analytical mean motion: %.10e rad/s\n',n);
fprintf('Simulated mean motion: %.10e rad/s\n',n_sim);

fprintf('Maximum radius drift: %.6e m\n',radius_drift);
fprintf('Maximum speed drift: %.6e m/s\n',speed_drift);

fprintf('Relative radius drift: %.6e\n',radius_drift/a);
fprintf('Relative speed drift: %.6e\n',speed_drift/v_ref);

%% LVLH frame verification

NK = length(tK);

% construct LVLH axes from simulated position and velocity
rhat = rK./rmag;
hK = cross(rK,vK,2);
hmag = vecnorm(hK,2,2);
hhat = hK./hmag;

o3 = -rhat;
o2 = -hhat;
o1 = cross(o2,o3,2);

% analytical LVLH frame for the circular orbit
u = n*tK;

rhat_analytic = [cos(u), ...
    sin(u)*cos(inc), ...
    sin(u)*sin(inc)];

vhat_analytic = [-sin(u), ...
    cos(u)*cos(inc), ...
    cos(u)*sin(inc)];

hhat_analytic = cross(rhat_analytic,vhat_analytic,2);

% calculate DCM and comparison errors
orth_error = zeros(NK,1);
frame_error = zeros(NK,1);

for k = 1:NK

    % simulated LVLH DCM
    C_sim = [o1(k,:);
             o2(k,:);
             o3(k,:)];

    % analytical LVLH DCM
    C_analytic = [vhat_analytic(k,:);
                 -hhat_analytic(k,:);
                 -rhat_analytic(k,:)];

    % orthonormality error (Frobenius norm)
    orth_error(k) = norm(C_sim*C_sim.'-eye(3),'fro');

    % relative rotation between the two frames
    R_diff = C_sim*C_analytic.';

    s = 0.5*norm([R_diff(3,2)-R_diff(2,3), ...
                  R_diff(1,3)-R_diff(3,1), ...
                  R_diff(2,1)-R_diff(1,2)]);

    c = (trace(R_diff)-1)/2;

    frame_error(k) = atan2d(s,c);

end

fprintf('\n--- LVLH frame ---\n');
fprintf('Maximum orthonormality error: %.6e\n', ...
    max(orth_error));
fprintf('Maximum frame angle difference: %.6e deg\n', ...
    max(frame_error));

%% J2 nodal precession

NJ = length(tJ);

% calculate orbital angular momentum
hJ = cross(rJ,vJ,2);

% calculate the ascending node direction
z_axis = repmat([0 0 1],NJ,1);
nodeJ = cross(z_axis,hJ,2);

% calculate and unwrap RAAN
RAAN_J = unwrap(atan2(nodeJ(:,2),nodeJ(:,1)));

% estimate mean RAAN rate from linear regression
coeff = polyfit(tJ,RAAN_J,1);
RAAN_rate_sim = coeff(1);

% analytical secular J2 precession rate
RAAN_rate_analytic = -1.5*J2*(RE/a)^2*n*cos(inc);

% predicted secular RAAN history
RAAN_analytic = RAAN_J(1)+RAAN_rate_analytic*tJ;

% convert rates to degrees per day
rate_sim_degday = rad2deg(RAAN_rate_sim)*86400;
rate_analytic_degday = rad2deg(RAAN_rate_analytic)*86400;

% compare rates
rate_error = abs(rate_sim_degday-rate_analytic_degday);

fprintf('\n--- J2 nodal precession ---\n');
fprintf('Simulated RAAN rate: %.8f deg/day\n', ...
    rate_sim_degday);
fprintf('Analytical RAAN rate: %.8f deg/day\n', ...
    rate_analytic_degday);
fprintf('Absolute rate difference: %.8f deg/day\n', ...
    rate_error);

fprintf('Analytical RAAN drift over one orbit: %.6f deg\n', ...
    rad2deg(RAAN_rate_analytic*T));

fprintf('Analytical RAAN drift over five orbits: %.6f deg\n', ...
    rad2deg(RAAN_rate_analytic*5*T));

fprintf('Earth rotation over one orbit: %.4f deg\n', ...
    rad2deg(omega_E*T));

%% figure 1: radius and speed conservation

f1 = figure('Theme','dark','Color','k','Position',[100 100 1000 720]);
tiledlayout(2,1,'TileSpacing','compact');

nexttile;
plot(tK/T,rmag-a, ...
    'Color',[0 0.85 1],'LineWidth',1.5);

style_dark_axes(gca);
xlim([0 5]);
xlabel('Time (orbits)','Color','w');
ylabel('Radius Error (m)','Color','w');
title('Unperturbed Orbital Radius Conservation','Color','w');

nexttile;
plot(tK/T,vmag-v_ref, ...
    'Color',[1 0.55 0.15],'LineWidth',1.5);

style_dark_axes(gca);
xlim([0 5]);
xlabel('Time (orbits)','Color','w');
ylabel('Speed Error (m/s)','Color','w');
title('Unperturbed Orbital Speed Conservation','Color','w');

%% figure 2: LVLH frame verification

f2 = figure('Theme','dark','Color','k','Position',[100 100 1000 720]);
tiledlayout(2,1,'TileSpacing','compact');

nexttile;
semilogy(tK/T,max(orth_error,eps), ...
    'Color',[0 0.85 1],'LineWidth',1.5);

style_dark_axes(gca);
xlim([0 5]);
xlabel('Time (orbits)','Color','w');
ylabel('Orthonormality Error','Color','w');
title('LVLH DCM Orthonormality','Color','w');

nexttile;
semilogy(tK/T,max(frame_error,eps), ...
    'Color',[0.35 1 0.45],'LineWidth',1.5);

style_dark_axes(gca);
xlim([0 5]);
xlabel('Time (orbits)','Color','w');
ylabel('Frame Angle Difference (deg)','Color','w');
title('Simulated vs. Analytical LVLH Frame','Color','w');

%% figure 3: J2 nodal precession

f3 = figure('Theme','dark','Color','k','Position',[100 100 1000 560]);

plot(tJ/T,rad2deg(RAAN_J-RAAN_J(1)), ...
    'Color',[0 0.85 1],'LineWidth',1.7);

hold on;

plot(tJ/T,rad2deg(RAAN_analytic-RAAN_analytic(1)), ...
    '--','Color',[1 0.55 0.15],'LineWidth',1.7);

style_dark_axes(gca);
xlim([0 5]);
xlabel('Time (orbits)','Color','w');
ylabel('Change in RAAN (deg)','Color','w');
title('J2 Nodal Precession over Five Orbits','Color','w');

legend('Simulink J2','Analytical Secular Prediction', ...
    'TextColor','w','Color','k','Location','best');

%% export figures to PDF

pdf_file = fullfile(results_dir,'orbit_verification.pdf');

exportgraphics(f1,pdf_file, ...
    'ContentType','vector','BackgroundColor','black');

exportgraphics(f2,pdf_file, ...
    'ContentType','vector','BackgroundColor','black', ...
    'Append',true);

exportgraphics(f3,pdf_file, ...
    'ContentType','vector','BackgroundColor','black', ...
    'Append',true);

%% interpretation of nodal drift

% the RAAN drift from J2 is approximately 0.065 deg per orbit.
% this makes a fixed orbital plane reasonable over one revolution.
% however, Earth rotates approximately 23.7 deg during that time,
% so treating its magnetic dipole as fixed in the inertial frame
% produces a more significant modeling error.

%% local helper functions

function style_dark_axes(ax)
    set(ax,'Color','k', ...
        'XColor','w', ...
        'YColor','w', ...
        'GridColor',[0.5 0.5 0.5], ...
        'FontSize',11);
    grid(ax,'on');
end
