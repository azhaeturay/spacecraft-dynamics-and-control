% numerical verification
%
% verify the DCM_to_quaternion function using:
% 1. 90 degrees about the z-axis
% 2. 45 degrees about the new x-axis

clear;
clc;
close all;

%% define rotation matrices

% rotation from A to B: 90 deg about z-axis
C3 = [cosd(90),  sind(90), 0;
    -sind(90),  cosd(90), 0;
    0,        0,       1];

% rotation from B to C: 45 deg about x-axis
C1 = [1, 0,          0;
    0, cosd(45),   sind(45);
    0, -sind(45),  cosd(45)];

%% compute combined DCM

C_C_A = C1 * C3;

%% convert DCM to quaternion

C_q_A_result = DCM_to_quaternion(C_C_A);

%% expected analytical result

C_q_A_expected = [sind(22.5)*cosd(45);
    sind(22.5)*sind(45);
    cosd(22.5)*sind(45);
    cosd(22.5)*cosd(45)];

%% display results

fprintf('Input DCM (C_C_A):\n');
disp(C_C_A);

fprintf('Computed Quaternion (C_q_A):\n');
disp(C_q_A_result);

fprintf('Expected Quaternion:\n');
disp(C_q_A_expected);

%% verification 1: compare quaternions

% q and -q represent the same rotation
error_norm = min( ...
    norm(C_q_A_result - C_q_A_expected), ...
    norm(C_q_A_result + C_q_A_expected));

fprintf('Quaternion Error Norm: %.10e\n', error_norm);

%% verification 2: reconstruct DCM

qv = C_q_A_result(1:3);
q4 = C_q_A_result(4);

qv_cross = [0,     -qv(3),  qv(2);
    qv(3),  0,     -qv(1);
    -qv(2),  qv(1),  0];

C_reconstructed = (q4^2 - qv.'*qv)*eye(3) ...
    - 2*q4*qv_cross ...
    + 2*(qv*qv.');

DCM_error = norm(C_reconstructed - C_C_A, 'fro');

fprintf('DCM Reconstruction Error: %.10e\n', DCM_error);
fprintf('Quaternion Norm: %.10f\n', norm(C_q_A_result));

%% final verification

if error_norm < 1e-10 && DCM_error < 1e-10
    fprintf('\nVerification PASSED.\n');
else
    fprintf('\nVerification FAILED.\n');
end
