%% frames, DCMs, and quaternions

clear; clc; close all;
results_dir = setup_spacecraft();
format long g

%% DCM construction and verification

% given Euler angles (degrees)
theta1 = 5;     % Roll
theta2 = -3;    % Pitch
theta3 = 4;     % Yaw

% convert to radians
phi   = deg2rad(theta1);
theta = deg2rad(theta2);
psi   = deg2rad(theta3);

% method 1: aerospace toolbox (ZYX sequence)
C_toolbox = angle2dcm(psi, theta, phi, 'ZYX');

% method 2: manual rotation matrices
R1 = [1 0 0;
      0 cos(phi) sin(phi);
      0 -sin(phi) cos(phi)];

R2 = [cos(theta) 0 -sin(theta);
      0 1 0;
      sin(theta) 0 cos(theta)];

R3 = [cos(psi) sin(psi) 0;
      -sin(psi) cos(psi) 0;
      0 0 1];

C_manual = R1 * R2 * R3;

% maximum element difference
err_C = max(abs(C_toolbox(:) - C_manual(:)));

% recover Euler angles
[yaw_rec, pitch_rec, roll_rec] = dcm2angle(C_toolbox, 'ZYX');
angles_rec = rad2deg([roll_rec, pitch_rec, yaw_rec]);

fprintf('\n--- DCM construction ---\n');
disp('DCM (Toolbox):');
disp(C_toolbox);
disp('DCM (Manual):');
disp(C_manual);

fprintf('Maximum DCM element difference: %.3e\n', err_C);
fprintf('Recovered [roll pitch yaw] (deg):\n');
disp(angles_rec);

%% quaternion conversions

% aerospace toolbox scalar-first quaternion
q_sf = dcm2quat(C_toolbox);

% convert to scalar-last convention
q_sl = q_sf2sl(q_sf);

% test conversion helpers
q_sf_test = q_sl2sf(q_sl);
q_sl_test = q_sf2sl(q_sf_test);

err_helper_sf = max(abs(q_sf_test - q_sf));
err_helper_sl = max(abs(q_sl_test - q_sl));

% convert quaternion back to DCM
C_roundtrip = quat2dcm(q_sf);
err_roundtrip = max(abs(C_roundtrip(:) - C_toolbox(:)));

% quaternion object method (frame rotation)
q_obj = quaternion(C_toolbox, 'rotmat', 'frame');
C_object = rotmat(q_obj, 'frame');
err_object = max(abs(C_object(:) - C_toolbox(:)));

% extract object components and account for q / -q equivalence
q_obj_sf = compact(q_obj);

if dot(q_obj_sf, q_sf) < 0
    q_obj_sf = -q_obj_sf;
end

err_quaternions = max(abs(q_obj_sf - q_sf));

fprintf('\n--- Quaternion conventions ---\n');
fprintf('Scalar-first quaternion [q0 q1 q2 q3]:\n');
disp(q_sf);

fprintf('Scalar-last quaternion [q1 q2 q3 q4]:\n');
disp(q_sl);

fprintf('Quaternion norm: %.15f\n', norm(q_sf));
fprintf('Quaternion-to-DCM error: %.3e\n', err_roundtrip);
fprintf('Quaternion object DCM error: %.3e\n', err_object);
fprintf('Difference between quaternion methods: %.3e\n', err_quaternions);
fprintf('Scalar-first helper test error: %.3e\n', err_helper_sf);
fprintf('Scalar-last helper test error: %.3e\n', err_helper_sl);

% verify agreement
assert(abs(norm(q_sf) - 1) < 1e-12);
assert(err_roundtrip < 1e-12);
assert(err_object < 1e-12);
assert(err_helper_sf < 1e-12);
assert(err_helper_sl < 1e-12);

%% Nadir vector in body frame

% Nadir vector in LVLH frame
o3 = [0; 0; 1];

% method 1: DCM transformation
c3_DCM = C_toolbox * o3;

% method 2: quaternion rotation
c3_quat = quatrotate(q_sf, o3.').';

% angle between vectors, in degrees
angle_error = atan2d(norm(cross(c3_DCM, c3_quat)), ...
                     dot(c3_DCM, c3_quat));

fprintf('\n--- Nadir in body axes ---\n');
fprintf('Nadir vector using DCM:\n');
disp(c3_DCM);

fprintf('Nadir vector using quaternion:\n');
disp(c3_quat);

fprintf('Angle between vectors (deg): %.3e\n', angle_error);

assert(angle_error < 1e-10);

%% figure: DCM and Nadir verification

figure('Theme','dark','Color', 'k');

subplot(1,2,1);
imagesc(C_toolbox);
axis equal tight;
colorbar;
title('LVLH-to-Body DCM Components');
xlabel('Column');
ylabel('Row');

subplot(1,2,2);
bar([c3_DCM, c3_quat]);
set(gca, 'XTick', 1:3, 'XTickLabel', {'x','y','z'});
grid on;
ylabel('Vector Component');
title('Nadir Vector Comparison');
legend('DCM', 'Quaternion', 'Location', 'best');

sgtitle('Attitude Representation Verification');

% export figure to PDF
exportgraphics(gcf, fullfile(results_dir,'attitude_representations.pdf'), 'ContentType', 'vector', 'BackgroundColor', 'black');

%% local helper functions

function q_sf = q_sl2sf(q_sl)
    % scalar-last -> toolbox scalar-first
    q_sf = [q_sl(4), q_sl(1:3)];
end

function q_sl = q_sf2sl(q_sf)
    % toolbox scalar-first -> scalar-last
    q_sl = [q_sf(2:4), q_sf(1)];
end
