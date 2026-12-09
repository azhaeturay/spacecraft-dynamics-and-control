close all; clearvars; clc

%% Magnetic B-dot detumbling over three orbits

results_dir = setup_spacecraft();

% define parameters
J = diag([3.45e-2 3.50e-2 6.20e-3]); % inertia matrix (kg*m^2)
z = 550e3;                           % altitude (m)
Re = 6378e3;                         % radius of earth (m)
r = Re + z;                          % orbital radius (m)
i = deg2rad(97.6);                   % inclination angle (rad)
n = 1.095e-3;                        % orbit angular speed (rad/s)
omega0 = [0.08; -0.06; 0.05];        % initial angular velocity (rad/s)
q0 = [0; 0; 0; 1];                   % initial quaternion
mum = 7.746e15;                      % earth magnetic dipole constant (Wb*m)
mmax = 0.2;                          % max magnetic dipole moment per axis (A*m^2)
sigmab = 100e-9;                     % magnetometer noise standard deviation (T)
Ts = 1;                              % magnetometer sampling period (s)
dt = 0.5;                            % RK4 step size (s)
cycles = 3;                          % number of orbital periods
orbitPeriod = 2*pi/n;                % orbit period (s)
t = 0:dt:cycles*orbitPeriod;         % time span (s)

% initial state vector
initialState = [omega0; q0];

% controller gains
k = [1e4 1e5 1e6];

% define controller cases
cases = ["Bang-bang"; "k = 10^4"; "k = 10^5"; "k = 10^6"];
numCases = length(cases);

% steps per magnetometer sample
stepsPerSample = round(Ts/dt);

% initialize results
omegaHist = zeros(3,length(t),numCases);
mHist = zeros(3,length(t),numCases);
qHist = zeros(4,length(t),numCases);

% simulate each controller case
for c = 1:numCases

    % initialize state history
    x = zeros(7,length(t));
    x(:,1) = initialState;

    % initialize magnetometer measurement
    rng(1,'twister');
    bmPrev = magnetic_field(t(1),q0,i,r,n,mum) ...
        + sigmab*randn(3,1);

    % initialize commanded magnetic dipole
    m = zeros(3,1);

    for j = 1:numel(t)-1

        if j > 1 && mod(j-1,stepsPerSample) == 0

            % obtain new magnetometer measurement
            bm = magnetic_field(t(j),x(4:7,j),i,r,n,mum) ...
                + sigmab*randn(3,1);

            % estimate magnetic field derivative
            bdot = (bm-bmPrev)/Ts;

            % store measurement for next sample
            bmPrev = bm;

            % B-dot control law
            if c == 1
                m = -mmax*sign(bdot);
            else
                m = -k(c-1)*bdot;
            end

            % saturate magnetic dipole per axis
            m = max(min(m,mmax),-mmax);

        end

        % store magnetic dipole history
        mHist(:,j,c) = m;

        % define dynamics function
        f = @(t,x) spacecraft_dynamics(t,x,J,m,i,r,n,mum);

        % propagate one time step forward
        xnext = rk4_step(f,t(j),x(:,j),dt);

        % normalize quaternion at new time step
        xnext(4:7) = xnext(4:7)/norm(xnext(4:7));

        % store updated state
        x(:,j+1) = xnext;

    end

    % store final held magnetic dipole
    mHist(:,end,c) = m;

    % extract state histories
    omegaHist(:,:,c) = x(1:3,:);
    qHist(:,:,c) = x(4:7,:);

end

%% compare angular velocity magnitudes

% compute angular velocity magnitudes
omegaMag = zeros(numCases,length(t));

for c = 1:numCases
    omegaMag(c,:) = rad2deg(vecnorm(omegaHist(:,:,c)));
end

% plot angular velocity magnitude for all controller cases
figure('Color','k');
hold on;

for c = 1:numCases
    plot(t/60,omegaMag(c,:),'LineWidth',1.5);
end

rateThreshold = 0.5;
yline(rateThreshold,'w--',sprintf('%.1f deg/s',rateThreshold),'LineWidth',1.2);

grid on;
xlabel('Time (min)');
ylabel('Angular Velocity Magnitude (deg/s)');
title('B-dot Detumbling: Controller Comparison');
legend(cases,'Location','best');

set(gca,'Color','k','XColor','w','YColor','w');
set(gca,'GridColor','w');
set(get(gca,'Title'),'Color','w');
xlim([0 t(end)/60]);

% export controller comparison
exportgraphics(gcf,fullfile(results_dir,'bdot_controller_comparison.pdf'), ...
    'ContentType','vector','BackgroundColor','k');
exportgraphics(gcf,fullfile(results_dir,'bdot_controller_comparison.png'), ...
    'Resolution',180,'BackgroundColor','k');

%% plot individual controller responses

% define export filenames
filenames = ["bdot_bang_bang.pdf", ...
    "bdot_gain_1e4.pdf", ...
    "bdot_gain_1e5.pdf", ...
    "bdot_gain_1e6.pdf"];
for c = 1:numCases

    figure('Color','k','Position',[100 100 900 850]);
    tiledlayout(3,1);

    % angular velocity components
    nexttile;
    plot(t/60,rad2deg(omegaHist(:,:,c)).','LineWidth',1.2);
    grid on;
    xlabel('Time (min)');
    ylabel('Angular Velocity (deg/s)');
    title("Angular Velocity: " + cases(c));
    legend('\omega_1','\omega_2','\omega_3','Location','best');

    set(gca,'Color','k','XColor','w','YColor','w');
    set(gca,'GridColor','w');
    set(get(gca,'Title'),'Color','w');
    xlim([0 t(end)/60]);

    % commanded magnetic dipole components
    nexttile;
    stairs(t/60,mHist(:,:,c).','LineWidth',1.0);
    grid on;
    xlabel('Time (min)');
    ylabel('Magnetic Dipole (A\cdot m^2)');
    title("Magnetic Dipole: " + cases(c));
    legend('m_1','m_2','m_3','Location','best');

    set(gca,'Color','k','XColor','w','YColor','w');
    set(gca,'GridColor','w');
    set(get(gca,'Title'),'Color','w');
    xlim([0 t(end)/60]);
    ylim([-1.1*mmax 1.1*mmax]);

    % zoomed-in magnetic dipole response
    nexttile;

    idx = t >= t(end)-60;

    stairs(t(idx)-t(find(idx,1)),mHist(:,idx,c).', ...
        'LineWidth',1.2);
    grid on;
    xlabel('Time Within Final 60 s (s)');
    ylabel('Magnetic Dipole (A\cdot m^2)');
    title("Magnetic Dipole (Final 60 s): " + cases(c));
    legend('m_1','m_2','m_3','Location','best');

    set(gca,'Color','k','XColor','w','YColor','w');
    set(gca,'GridColor','w');
    set(get(gca,'Title'),'Color','w');

    xlim([0 60]);
    xticks(0:10:60);
    ylim([-1.1*mmax 1.1*mmax]);

    % export controller response
    exportgraphics(gcf,fullfile(results_dir,filenames(c)), ...
        'ContentType','image','Resolution',300, ...
        'BackgroundColor','k');
end

%% report detumbling performance

% initialize performance metrics
detumbleTime = nan(numCases,1);
sustainedBelowTime = nan(numCases,1);
finalRate = zeros(numCases,1);

for c = 1:numCases

    % find first time angular velocity reaches 0.5 deg/s
    idx = find(omegaMag(c,:) <= rateThreshold,1,'first');

    if ~isempty(idx)
        detumbleTime(c) = t(idx)/60;
    end

    % Find the first sample of the final interval strictly below the threshold.
    lastOutside = find(~(omegaMag(c,:) < rateThreshold),1,'last');
    if isempty(lastOutside)
        sustainedBelowTime(c) = t(1)/60;
    elseif lastOutside < numel(t)
        sustainedBelowTime(c) = t(lastOutside+1)/60;
    end

    % final angular velocity magnitude
    finalRate(c) = omegaMag(c,end);

end

% display performance metrics
fprintf('Final sample: %.4f min (%.0f orbital revolutions nominal).\n',t(end)/60,cycles);
results = table(cases,detumbleTime,sustainedBelowTime,finalRate, ...
    'VariableNames',{'Controller', ...
    'FirstCrossing_min', ...
    'SustainedBelow_min', ...
    'FinalRate_deg_s'});

disp(results);

function xdot = spacecraft_dynamics(t,x,J,m,i,r,n,mum)

% extract states
omega = x(1:3);
q = x(4:7);
qv = q(1:3);
q4 = q(4);

% compute DCM from quaternion
BCL = quaternion_to_DCM(q);

% compute body-frame magnetic field
Bb = magnetic_field(t,q,i,r,n,mum);

% compute magnetic control torque
BTc = cross(m,Bb);

% rotational dynamics
omegadot = J\(-skew_matrix(omega)*J*omega + BTc);

% compute angular velocity relative to LVLH
LwLN = [0; -n; 0];
BwLN = BCL * LwLN;
omegaRel = omega - BwLN;

% quaternion kinematics
qvdot = (1/2)*(q4*eye(3) + skew_matrix(qv))*omegaRel;
q4dot = -(1/2)*qv.'*omegaRel;

% assemble state derivative
xdot = [omegadot; qvdot; q4dot];

end

function Bb = magnetic_field(t,q,i,r,n,mum)

% compute dipole field in LVLH frame
Lbo = lvlh_dipole_field(i,r,n,t,mum);

% transform dipole field to body frame
BCL = quaternion_to_DCM(q);
Bb = BCL*Lbo;

end

function xnext = rk4_step(f,t,x,dt)
% propagate state using fourth-order Runge-Kutta

k1 = f(t,x);
k2 = f(t+dt/2,x+(dt/2)*k1);
k3 = f(t+dt/2,x+(dt/2)*k2);
k4 = f(t+dt,x+dt*k3);

xnext = x+(dt/6)*(k1+2*k2+2*k3+k4);

end
