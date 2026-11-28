function B_q_A = DCM_to_quaternion(B_C_A)
% converts a DCM into a quaternion.
%
% input:
%   B_C_A - direction cosine matrix from frame A to B (3x3)
%
% output:
%   B_q_A - quaternion from frame A to B (4x1)
%
% convention:
%   q = [q1; q2; q3; q4], scalar component last.
%
% method:
%   select the largest quaternion component to avoid
%   division by small values.

%% extract DCM elements

C11 = B_C_A(1,1);
C12 = B_C_A(1,2);
C13 = B_C_A(1,3);

C21 = B_C_A(2,1);
C22 = B_C_A(2,2);
C23 = B_C_A(2,3);

C31 = B_C_A(3,1);
C32 = B_C_A(3,2);
C33 = B_C_A(3,3);

%% calculate quaternion component squares

q_squared = (1/4) * [ ...
    1 + C11 - C22 - C33;
    1 - C11 + C22 - C33;
    1 - C11 - C22 + C33;
    1 + C11 + C22 + C33];

%% select largest quaternion component

[~, idx] = max(q_squared);

B_q_A = zeros(4,1);

B_q_A(idx) = sqrt(max(q_squared(idx), 0));

%% calculate remaining quaternion components

switch idx

    case 1  % q1 is largest

        q1 = B_q_A(1);

        B_q_A(2) = (C12 + C21) / (4*q1);
        B_q_A(3) = (C13 + C31) / (4*q1);
        B_q_A(4) = (C23 - C32) / (4*q1);

    case 2  % q2 is largest

        q2 = B_q_A(2);

        B_q_A(1) = (C12 + C21) / (4*q2);
        B_q_A(3) = (C23 + C32) / (4*q2);
        B_q_A(4) = (C31 - C13) / (4*q2);

    case 3  % q3 is largest

        q3 = B_q_A(3);

        B_q_A(1) = (C13 + C31) / (4*q3);
        B_q_A(2) = (C23 + C32) / (4*q3);
        B_q_A(4) = (C12 - C21) / (4*q3);

    case 4  % q4 is largest

        q4 = B_q_A(4);

        B_q_A(1) = (C23 - C32) / (4*q4);
        B_q_A(2) = (C31 - C13) / (4*q4);
        B_q_A(3) = (C12 - C21) / (4*q4);

end

%% normalize quaternion

B_q_A = B_q_A / norm(B_q_A);

% choose positive scalar component when possible
if B_q_A(4) < 0
    B_q_A = -B_q_A;
end

end
