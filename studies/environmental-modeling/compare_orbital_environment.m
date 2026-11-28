%% environmental model comparisons

clear; clc; close all;
results_dir = setup_spacecraft();
format long g

%% orbital and Earth parameters

mu = 3.986004418e14;      % Earth gravitational parameter (m^3/s^2)
RE = 6378.137e3;          % Earth equatorial radius (m)
h = 500e3;                % orbit altitude (m)
r = RE + h;               % orbital radius (m)
inc = deg2rad(97.4);      % orbit inclination (rad)
n = sqrt(mu/r^3);         % mean motion (rad/s)
T = 2*pi/n;               % orbital period (s)
N = 1440;                 % number of orbit samples

t = linspace(0,T,N).';
u = n*t;
t_orbits = t/T;

% orbit position in inertial frame N
rhat = [cos(u), sin(u)*cos(inc), sin(u)*sin(inc)];
r_N = r*rhat;

% epoch and Earth rotation
epoch = datetime(2025,6,21,12,0,0,'TimeZone','UTC');
jd0 = juliandate(epoch);
Tc = (jd0 - 2451545.0)/36525;

% approximate Greenwich mean sidereal time at epoch
gmst0_deg = 280.46061837 + 360.98564736629*(jd0-2451545) ...
    + 0.000387933*Tc^2 - Tc^3/38710000;

gmst0 = deg2rad(mod(gmst0_deg,360));
omega_E = 7.2921150e-5;
alpha = gmst0 + omega_E*t;

% rotate orbit positions from ECI to ECEF
ca = cos(alpha);
sa = sin(alpha);

r_ECEF = [ca.*r_N(:,1) + sa.*r_N(:,2), ...
         -sa.*r_N(:,1) + ca.*r_N(:,2), ...
          r_N(:,3)];

% geodetic coordinates: latitude, longitude, altitude
lla = ecef2lla(r_ECEF);
lat = lla(:,1);
lon = lla(:,2);
alt = lla(:,3);

fprintf('\n--- orbital setup ---\n');
fprintf('Epoch: 21-Jun-2025 12:00:00 UTC\n');
fprintf('Orbital altitude: %.1f km\n',h/1e3);
fprintf('Orbital period: %.3f min\n',T/60);
fprintf('Number of samples: %d\n',N);

%% atmospheric density comparison

rho_ref = 5e-13;          % reference density (kg/m^3)

% illustrative solar conditions: [F10.7, ap]
solar_conditions = [70 4;
                    150 15;
                    250 40];

condition_names = {'Quiet','Moderate','Active'};
rho_atm = zeros(N,3);

% date and local solar time inputs
year_array = 2025*ones(N,1);
day_array = 172*ones(N,1);
UT_seconds = 12*3600 + t;
local_solar_time = mod(UT_seconds/3600 + lon/15,24);

% use all seven geomagnetic index entries
flags = ones(1,23);
flags(9) = -1;

fprintf('\n--- atmosphere ---\n');

for j = 1:3

    F107 = solar_conditions(j,1);
    ap = solar_conditions(j,2);

    F107_avg = F107*ones(N,1);
    F107_daily = F107*ones(N,1);
    ap_array = ap*ones(N,7);

    [~,rho_output] = atmosnrlmsise00( ...
        alt,lat,lon,year_array,day_array,UT_seconds, ...
        local_solar_time,F107_avg,F107_daily, ...
        ap_array,flags,'Oxygen','None');

    % sixth column contains total mass density for the selected oxygen option
    rho_atm(:,j) = rho_output(:,6);

    rho_mean = mean(rho_atm(:,j));
    rho_ratio = rho_mean/rho_ref;

    fprintf('\n%s conditions: F10.7 = %.0f, ap = %.0f\n', ...
        condition_names{j},F107,ap);
    fprintf('Mean density: %.5e kg/m^3\n',rho_mean);
    fprintf('Mean density / reference: %.4f\n',rho_ratio);
    fprintf('Drag torque scaling: %.4f x reference\n',rho_ratio);

end

% evaluate COESA at 500 km
[T_coesa,~,P_coesa,rho_coesa] = atmoscoesa(h,'None');

fprintf('\nCOESA extrapolation at 500 km:\n');
fprintf('Temperature: %.4e K\n',T_coesa);
fprintf('Pressure: %.4e Pa\n',P_coesa);
fprintf('Density: %.4e kg/m^3\n',rho_coesa);
fprintf('COESA is outside its valid atmospheric range.\n');

%% magnetic field comparison

% tilted dipole parameters
mu_m = 7.96e15;

mhat_N = -[sind(11.5)*cosd(70);
           sind(11.5)*sind(70);
           cosd(11.5)];

% simplified dipole fixed in inertial frame N
dot_m = rhat*mhat_N;
B_dipole = (mu_m/r^3)*(3*dot_m.*rhat - mhat_N.');

% Earth-fixed version of dipole for rotation comparison
C_EN0 = [cos(gmst0) sin(gmst0) 0;
        -sin(gmst0) cos(gmst0) 0;
         0 0 1];

mhat_ECEF = C_EN0*mhat_N;

B_dipole_rot = zeros(N,3);
B_model_N = zeros(N,3);

% decimal year for magnetic field model
decimal_year = decyear(2025,6,21);

% use WMM2025 if available, otherwise IGRF
try
    wrldmagm(alt(1),lat(1),lon(1),decimal_year,'2025');
    magnetic_model = 'WMM2025';
    use_wmm = true;
catch ME
    warning('WMM2025 unavailable: %s',ME.message);
    magnetic_model = 'IGRF (installed default generation)';
    use_wmm = false;
end

for k = 1:N

    % ECI to ECEF rotation matrix
    C_EN = [ca(k) sa(k) 0;
           -sa(k) ca(k) 0;
            0 0 1];

    % magnetic field model returns NED components in nT
    if use_wmm
        B_NED = wrldmagm(alt(k),lat(k),lon(k), ...
            decimal_year,'2025');
    else
        B_NED = igrfmagm(alt(k),lat(k),lon(k), ...
            decimal_year);
    end

    % convert NED to ECEF, then ECEF to inertial N
    C_NED_E = dcmecef2ned(lat(k),lon(k));
    B_ECEF = C_NED_E.'*(B_NED(:)*1e-9);
    B_model_N(k,:) = (C_EN.'*B_ECEF).';

    % rotate dipole with Earth instead of fixing it in N
    mhat_rot_N = C_EN.'*mhat_ECEF;
    dot_rot = dot(mhat_rot_N,rhat(k,:).');

    B_dipole_rot(k,:) = (mu_m/r^3)* ...
        (3*dot_rot*rhat(k,:) - mhat_rot_N.');

end

% magnetic field magnitudes
B_model_mag = vecnorm(B_model_N,2,2);
B_dip_mag = vecnorm(B_dipole,2,2);

% relative magnitude difference, referenced to WMM/IGRF
relative_B = abs(B_model_mag - B_dip_mag)./B_model_mag;

% direction difference between model and fixed dipole
cos_angle = sum(B_model_N.*B_dipole,2)./ ...
    (B_model_mag.*B_dip_mag);

cos_angle = max(-1,min(1,cos_angle));
angle_B = acosd(cos_angle);

% isolate the effect of rotating the dipole with Earth
B_rot_mag = vecnorm(B_dipole_rot,2,2);

cos_rotation = sum(B_dipole.*B_dipole_rot,2)./ ...
    (B_dip_mag.*B_rot_mag);

cos_rotation = max(-1,min(1,cos_rotation));
angle_rotation = acosd(cos_rotation);

fprintf('\n--- magnetic field ---\n');
fprintf('Magnetic field model: %s\n',magnetic_model);
fprintf('Epoch: 21-Jun-2025 12:00:00 UTC\n');
fprintf('Maximum relative magnitude difference: %.4f %%\n', ...
    100*max(relative_B));
fprintf('Maximum direction difference: %.4f deg\n', ...
    max(angle_B));
fprintf('Maximum Earth-rotation-only difference: %.4f deg\n', ...
    max(angle_rotation));

% the fixed inertial dipole model neglects Earth rotation,
% which changes the dipole's orientation relative to N.


%% gravity comparison

% point-mass gravity acceleration
g_point = -(mu/r^3)*r_ECEF;
g_point_mag = vecnorm(g_point,2,2);

% Aerospace Toolbox J2 gravity model
[gx2,gy2,gz2] = gravityzonal(r_ECEF,'Earth',2);
g_J2 = [gx2,gy2,gz2];
g_J2_mag = vecnorm(g_J2,2,2);

% Aerospace Toolbox gravity model through J4
[gx4,gy4,gz4] = gravityzonal(r_ECEF,'Earth',4);
g_J4 = [gx4,gy4,gz4];
g_J4_mag = vecnorm(g_J4,2,2);

% isolate the J2 contribution relative to point-mass gravity
g_perturb = g_J2 - g_point;
J2_fraction = vecnorm(g_perturb,2,2)./g_point_mag;

% compare the J2 and J2-J4 gravity models
g_higher_order = g_J4 - g_J2;
higher_order_fraction = vecnorm(g_higher_order,2,2)./g_point_mag;

fprintf('\n--- gravity ---\n');
fprintf('Point-mass acceleration: %.8f m/s^2\n',mu/r^2);
fprintf('Mean J2-model acceleration: %.8f m/s^2\n', ...
    mean(g_J2_mag));
fprintf('Mean J2-J4 acceleration: %.8f m/s^2\n', ...
    mean(g_J4_mag));

fprintf('Maximum J2 contribution: %.6f %%\n', ...
    100*max(J2_fraction));
fprintf('Mean J2 contribution: %.6f %%\n', ...
    100*mean(J2_fraction));

fprintf('Maximum J3-J4 additional contribution: %.6f %%\n', ...
    100*max(higher_order_fraction));

% point-mass gravity is adequate for first-order
% gravity-gradient attitude modeling over one orbit,
% while J2-J4 improves the higher-precision gravity field.


%% figure 1: atmospheric density

f1 = figure('Theme','dark','Color','k','Position',[100 100 1000 580]);

colors = [0 0.85 1;
          1 0.45 0.15;
          0.30 1 0.45];

hold on;

for j = 1:3
    semilogy(t_orbits,rho_atm(:,j), ...
        'Color',colors(j,:),'LineWidth',1.8);
end

semilogy(t_orbits,rho_ref*ones(N,1),'--', ...
    'Color',[1 0.9 0.15],'LineWidth',1.8);

style_dark_axes(gca);
xlabel('Time (orbits)','Color','w');
ylabel('Density (kg/m^3)','Color','w');
title('Atmospheric Density at 500 km','Color','w');

legend('Quiet','Moderate','Active','Reference', ...
    'TextColor','w','Color','k','Location','best');

% use a logarithmic density axis
set(gca,'YScale','log');
ylim([1e-14 1e-11]);

%% figure 2: magnetic field comparison

f2 = figure('Theme','dark','Color','k','Position',[100 100 1000 720]);
tiledlayout(2,1,'TileSpacing','compact');

nexttile;
plot(t_orbits,B_model_mag*1e9,'Color',[0 0.85 1], ...
    'LineWidth',1.6);
hold on;
plot(t_orbits,B_dip_mag*1e9,'--', ...
    'Color',[1 0.55 0.15],'LineWidth',1.6);

style_dark_axes(gca);
xlabel('Time (orbits)','Color','w');
ylabel('Field Magnitude (nT)','Color','w');
title('Magnetic Field Magnitude Comparison','Color','w');
legend(magnetic_model,'Fixed Dipole', ...
    'TextColor','w','Color','k','Location','best');

nexttile;
plot(t_orbits,angle_B,'Color',[0.35 1 0.45], ...
    'LineWidth',1.6);
hold on;
plot(t_orbits,angle_rotation,'--', ...
    'Color',[1 0.85 0.15],'LineWidth',1.6);

style_dark_axes(gca);
xlabel('Time (orbits)','Color','w');
ylabel('Angular Difference (deg)','Color','w');
title('Magnetic Field Direction Differences','Color','w');
legend('Model vs. Fixed Dipole','Fixed vs. Rotating Dipole', ...
    'TextColor','w','Color','k','Location','best');

%% figure 3: gravity comparison

f3 = figure('Theme','dark','Color','k','Position',[100 100 1000 720]);
tiledlayout(2,1,'TileSpacing','compact');

nexttile;
plot(t_orbits,g_point_mag,'Color',[0 0.85 1], ...
    'LineWidth',1.8);
hold on;

plot(t_orbits,g_J2_mag,'--', ...
    'Color',[1 0.55 0.15],'LineWidth',1.8);

plot(t_orbits,g_J4_mag,':', ...
    'Color',[0.35 1 0.45],'LineWidth',2.0);

style_dark_axes(gca);
xlabel('Time (orbits)','Color','w');
ylabel('Gravity (m/s^2)','Color','w');
title('Point-Mass vs. Zonal Gravity','Color','w');

legend('Point Mass','J2 Model','J2-J4 Model', ...
    'TextColor','w','Color','k','Location','best');

nexttile;
plot(t_orbits,100*J2_fraction, ...
    'Color',[0.35 1 0.45],'LineWidth',1.8);

style_dark_axes(gca);
xlabel('Time (orbits)','Color','w');
ylabel('Relative Contribution (%)','Color','w');
title('J2 Acceleration Contribution','Color','w');

%% export all figures to a single PDF

pdf_file = fullfile(results_dir,'orbital_environment.pdf');

exportgraphics(f1,pdf_file, ...
    'ContentType','vector','BackgroundColor','black');

exportgraphics(f2,pdf_file, ...
    'ContentType','vector','BackgroundColor','black', ...
    'Append',true);

exportgraphics(f3,pdf_file, ...
    'ContentType','vector','BackgroundColor','black', ...
    'Append',true);

%% local helper functions

function style_dark_axes(ax)
    set(ax,'Color','k', ...
        'XColor','w', ...
        'YColor','w', ...
        'GridColor',[0.5 0.5 0.5], ...
        'FontSize',11);
    grid(ax,'on');
end
