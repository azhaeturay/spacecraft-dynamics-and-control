function B_L = lvlh_dipole_field(i,r,n,t,dipole_constant)
% Centered, spin-axis-aligned Earth dipole along a prescribed circular orbit.
% t is in seconds, i is in radians, and r is in meters. Columns of
% B_L are in tesla, in along-track, opposite-normal, nadir axis order.
t = t(:).';
B_L = (dipole_constant/r^3)*[sin(i)*cos(n*t);
    -cos(i)*ones(size(t));
    2*sin(i)*sin(n*t)];
end
