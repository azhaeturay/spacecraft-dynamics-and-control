% numerical verification
%
% verify the C_q_A function using two successive rotations:
% 1. 90 degrees about the z-axis (A to B)
% 2. 45 degrees about the new x-axis (B to C)

clear;
clc;
close all;

%% define input quaternions

% rotation from A to B: 90 deg about z-axis
B_q_A = [0;
    0;
    sind(45);
    cosd(45)];

% rotation from B to C: 45 deg about x-axis
C_q_B = [sind(22.5);
    0;
    0;
    cosd(22.5)];

%% compute combined quaternion

C_q_A_result = C_q_A(B_q_A, C_q_B);

%% expected analytical result

C_q_A_expected = [0.27059805;
    0.27059805;
    0.65328148;
    0.65328148];

%% display Results

fprintf('Computed Quaternion (C_q_A):\n');
disp(C_q_A_result);

fprintf('Expected Quaternion:\n');
disp(C_q_A_expected);

%% verification

error_norm = norm(C_q_A_result - C_q_A_expected);

fprintf('Error Norm: %.10e\n', error_norm);
fprintf('Quaternion Norm: %.10f\n', norm(C_q_A_result));

if error_norm < 1e-6
    fprintf('Verification PASSED.\n');
else
    fprintf('Verification FAILED.\n');
end
