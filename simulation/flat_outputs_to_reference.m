function reference = flat_outputs_to_reference(time,position,velocity, ...
    acceleration,jerk,heading,heading_rate,gravity)
%FLAT_OUTPUTS_TO_REFERENCE State reconstruction, Eq. (21)--(23) of the paper.
% Body axes are x_B right, y_B forward, z_B up. Columns are time samples.

arguments
    time (:,1) double
    position (3,:) double
    velocity (3,:) double
    acceleration (3,:) double
    jerk (3,:) double
    heading (1,:) double
    heading_rate (1,:) double
    gravity (1,1) double = 9.81
end
sample_count = numel(time);
assert(size(position,2)==sample_count && size(velocity,2)==sample_count ...
    && size(acceleration,2)==sample_count && size(jerk,2)==sample_count ...
    && numel(heading)==sample_count && numel(heading_rate)==sample_count, ...
    'Flat-output arrays must share the time dimension.');

rotation = zeros(3,3,sample_count);
eta = zeros(3,sample_count);
omega_B = zeros(3,sample_count);
thrust = zeros(1,sample_count);
for sample_index = 1:sample_count
    a_r = acceleration(:,sample_index)+gravity*[0;0;1];
    a_norm = norm(a_r);
    assert(a_norm>1e-10,'Flat reconstruction has zero required thrust.');
    z_b = a_r/a_norm;
    psi = heading(sample_index);
    psi_dot = heading_rate(sample_index);
    y_psi = [-sin(psi);cos(psi);0];
    y_psi_dot = psi_dot*[-cos(psi);-sin(psi);0];
    cross_vector = cross(y_psi,z_b);
    cross_norm = norm(cross_vector);
    assert(cross_norm>1e-10, ...
        'Heading direction is parallel to the required thrust axis.');
    x_b = cross_vector/cross_norm;
    y_b = cross(z_b,x_b);
    R = [x_b,y_b,z_b];

    z_b_dot = (eye(3)-z_b*z_b')*jerk(:,sample_index)/a_norm;
    cross_dot = cross(y_psi_dot,z_b)+cross(y_psi,z_b_dot);
    x_b_dot = (eye(3)-x_b*x_b')*cross_dot/cross_norm;
    y_b_dot = cross(z_b_dot,x_b)+cross(z_b,x_b_dot);
    R_dot = [x_b_dot,y_b_dot,z_b_dot];
    omega_hat = R'*R_dot;
    omega_hat = (omega_hat-omega_hat')/2;
    omega_B(:,sample_index) = [omega_hat(3,2); ...
        omega_hat(1,3);omega_hat(2,1)];

    eta(:,sample_index) = rotation_to_zyx(R);
    rotation(:,:,sample_index) = R;
    thrust(sample_index) = a_norm;
end

reference.time = time;
reference.position = position;
reference.velocity = velocity;
reference.acceleration = acceleration;
reference.jerk = jerk;
reference.heading = heading;
reference.heading_rate = heading_rate;
reference.rotation_B_to_G = rotation;
reference.eta = eta;
reference.omega_B = omega_B;
reference.state = [position;velocity;eta;omega_B];
reference.specific_thrust = thrust;
end

function eta = rotation_to_zyx(R)
theta = asin(max(-1,min(1,-R(3,1))));
phi = atan2(R(3,2),R(3,3));
psi = atan2(R(2,1),R(1,1));
eta = [phi;theta;psi];
end
