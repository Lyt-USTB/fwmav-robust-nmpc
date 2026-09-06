function eta = rotation_to_zyx(R)
%ROTATION_TO_ZYX Convert a proper rotation matrix to Z-Y-X Euler angles.

assert(isequal(size(R),[3,3]));
theta = asin(max(-1,min(1,-R(3,1))));
phi = atan2(R(3,2),R(3,3));
psi = atan2(R(2,1),R(1,1));
eta = [phi;theta;psi];
end
