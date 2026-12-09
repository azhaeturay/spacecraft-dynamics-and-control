function C = quaternion_to_DCM(q)
% Convert a scalar-last quaternion into its passive A-to-B DCM.
% q = [q1; q2; q3; q4] represents the same rotation as -q.

% normalize quaternion
q = q(:)/norm(q);

% extract vector and scalar components
qv = q(1:3);
q4 = q(4);

% compute DCM
C = (q4^2 - qv.'*qv)*eye(3) ...
    + 2*qv*qv.' - 2*q4*skew_matrix(qv);

end
