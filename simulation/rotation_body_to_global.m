function R = rotation_body_to_global(eta)
%ROTATION_BODY_TO_GLOBAL Z-Y-X Euler rotation for [roll;pitch;yaw].

phi = eta(1);
theta = eta(2);
psi = eta(3);
cphi = cos(phi); sphi = sin(phi);
ctheta = cos(theta); stheta = sin(theta);
cpsi = cos(psi); spsi = sin(psi);
R = [cpsi*ctheta, cpsi*stheta*sphi-spsi*cphi, ...
        cpsi*stheta*cphi+spsi*sphi; ...
     spsi*ctheta, spsi*stheta*sphi+cpsi*cphi, ...
        spsi*stheta*cphi-cpsi*sphi; ...
     -stheta, ctheta*sphi, ctheta*cphi];
end
