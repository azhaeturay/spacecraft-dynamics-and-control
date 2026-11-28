function C_q_A = C_q_A(B_q_A, C_q_B)
% computes the quaternion transformation from frame A to C.
%
% inputs:
%   B_q_A - quaternion from frame A to B (4x1)
%   C_q_B - quaternion from frame B to C (4x1)
%
% output:
%   C_q_A - quaternion from frame A to C (4x1)
%
% convention: q = [q1; q2; q3; q4], scalar component last.
% composition: C_q_A = C_q_B (otimes) B_q_A

% ensure column vectors
B_q_A = B_q_A(:);
C_q_B = C_q_B(:);

% extract vector and scalar components of C_q_B
qv = C_q_B(1:3);
q4 = C_q_B(4);

% skew-symmetric cross-product matrix
qv_cross = [     0, -qv(3),  qv(2);
    qv(3),      0, -qv(1);
    -qv(2),  qv(1),      0];

% quaternion multiplication matrix [C_q_B (otimes)]
Q = [q4*eye(3) - qv_cross, qv;
    -qv.',                  q4];

% compute the combined quaternion
C_q_A = Q * B_q_A;

end
