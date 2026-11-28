function test_attitude_utilities()
% Exercise all four largest-component branches with passive frame rotations.
axes_to_test = eye(3);
for j = 1:3
    axis = axes_to_test(:,j);
    C = 2*axis*axis' - eye(3);
    q = DCM_to_quaternion(C);
    assert(abs(norm(q)-1) < 1e-12);
    assert(abs(abs(q(j))-1) < 1e-12 && abs(q(4)) < 1e-12);
end
assert(norm(DCM_to_quaternion(eye(3))-[0;0;0;1]) < 1e-12);
qz = [0;0;sind(45);cosd(45)];
qx = [sind(22.5);0;0;cosd(22.5)];
Cz = [0 1 0;-1 0 0;0 0 1];
Cx = [1 0 0;0 cosd(45) sind(45);0 -sind(45) cosd(45)];
q = C_q_A(qz,qx);
ref = DCM_to_quaternion(Cx*Cz);
assert(min(norm(q-ref),norm(q+ref)) < 1e-12);
disp('Attitude utility checks passed.');
end
