function E = euler_rate_matrix(eta)
%EULER_RATE_MATRIX Map body angular velocity to Z-Y-X Euler rates.

phi = eta(1);
theta = eta(2);
assert(abs(cos(theta))>1e-6,'ZYX Euler-rate map is near singular.');
E = [1,sin(phi)*tan(theta),cos(phi)*tan(theta); ...
     0,cos(phi),-sin(phi); ...
     0,sin(phi)/cos(theta),cos(phi)/cos(theta)];
end
