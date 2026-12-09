function test_attitude_utilities()
% Exercise all four largest-component branches with passive frame rotations.
axes_to_test = eye(3);
for j = 1:3
    axis = axes_to_test(:,j);
    C = 2*axis*axis' - eye(3);
    q = DCM_to_quaternion(C);
    assert(abs(norm(q)-1) < 1e-12);
    assert(abs(abs(q(j))-1) < 1e-12 && abs(q(4)) < 1e-12);
    assert(norm(quaternion_to_DCM(q)-C,'fro') < 1e-12);
end
assert(norm(DCM_to_quaternion(eye(3))-[0;0;0;1]) < 1e-12);
qz = [0;0;sind(45);cosd(45)];
qx = [sind(22.5);0;0;cosd(22.5)];
Cz = [0 1 0;-1 0 0;0 0 1];
Cx = [1 0 0;0 cosd(45) sind(45);0 -sind(45) cosd(45)];
q = C_q_A(qz,qx);
ref = DCM_to_quaternion(Cx*Cz);
assert(min(norm(q-ref),norm(q+ref)) < 1e-12);
assert(norm(quaternion_to_DCM(qz)-Cz,'fro') < 1e-12);
assert(norm(quaternion_to_DCM(q)-Cx*Cz,'fro') < 1e-12);
assert(isequal(quaternion_to_DCM(q),quaternion_to_DCM(-q)));

% The circular LVLH field has along-track cosine and nadir sine
% components. Its opposite-normal component is constant.
r = 6928e3;
n = 1.095e-3;
dipole_constant = 7.746e15;
field = lvlh_dipole_field(pi/2,r,n,[0 pi/(2*n)],dipole_constant);
expected = (dipole_constant/r^3)*[1 0; 0 0; 0 2];
assert(norm(field-expected,'fro') < 1e-16);
s = [1;2;3];
w = [-4;5;-6];
assert(isequal(skew_matrix(s)*w,cross(s,w)));
disp('Attitude utility checks passed.');
end
