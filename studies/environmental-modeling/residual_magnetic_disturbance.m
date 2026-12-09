close all; clearvars; clc

%% Residual magnetic disturbance torque

results_dir = setup_spacecraft();

% attitude parameters
phi = deg2rad(0);         % 1-axis euler angle (rad)
theta = deg2rad(0);       % 2-axis euler angle (rad)
psi = deg2rad(0);         % 3-axis euler angle (rad)

% orbital parameters
mu = 3.986004418e14;      % m^3 * s^-2
i = deg2rad([0, 45, 90]); % angle of inclination (rad)
r = 6878e3;              % orbital radius (m)
n = sqrt(mu/r^3);         % rad/s
T = 2*pi / n;             % orbital period (s)

% magnetic parameters
mum = 7.96e15;       % scaled earth's magnetic dipole constant (Wb*m)
Bms = [1; 1; 1];     % spacecraft's residual magnetic dipole moment (A*m^2)

% simulate magnetic torque disturbances
t = linspace(0,T,1000);
Tpeak = zeros(1,length(i));
fieldHistory = zeros(3,numel(t),numel(i));
torqueHistory = zeros(size(fieldHistory));
C_BL = angle2dcm(psi,theta,phi,'ZYX');

for k = 1:length(i)

    % compute magnetic field and torque histories
    Bb = C_BL * lvlh_dipole_field(i(k),r,n,t,mum);
    BTm = cross(repmat(Bms,1,numel(t)),Bb,1);
    fieldHistory(:,:,k) = Bb;
    torqueHistory(:,:,k) = BTm;

    % compute peak magnetic torque magnitude
    Tpeak(k) = max(vecnorm(BTm));

    % plot magnetic field components
    figure('Color','k');

    plot(t/60,Bb(1,:)*1e6,'r','LineWidth',1.5);
    hold on;
    plot(t/60,Bb(2,:)*1e6,'g','LineWidth',1.5);
    plot(t/60,Bb(3,:)*1e6,'c--','LineWidth',1.5);

    grid on;
    xlabel('Time (min)');
    ylabel('Magnetic Field (\muT)');
    title(sprintf('Magnetic Field: i = %.0f°',rad2deg(i(k))));
    legend('B_x','B_y','B_z','Location','best');

    set(gca,'Color','k','XColor','w','YColor','w');
    set(gca,'GridColor','w');
    set(get(gca,'Title'),'Color','w');

    xlim([0 T/60]);
    ylim([-60 60]);
    yticks(-60:20:60);
    xticks(0:10:T/60);

end

%% Compare disturbance torque magnitudes

fig = figure('Color','k');
hold on;
colors = {'c-','m--','g-.'};
for k = 1:numel(i)
    plot(t/60,1e6*vecnorm(torqueHistory(:,:,k)),colors{k},'LineWidth',1.5);
end
grid on;
set(gca,'Color','k','XColor','w','YColor','w','GridColor','w');
xlabel('Time (min)');
ylabel('Torque Magnitude (\muN\cdot m)');
title('Residual Magnetic Disturbance Torque','Color','w');
legend(compose('Inclination %.0f°',rad2deg(i)),'Location','best');
xlim([0 T/60]);
exportgraphics(fig,fullfile(results_dir,'residual_magnetic_torque.png'), ...
    'Resolution',180,'BackgroundColor','k');

%% Report peak torques

results = table(rad2deg(i(:)),Tpeak(:), ...
    'VariableNames',{'Inclination_deg','PeakTorque_Nm'});

disp(results);
