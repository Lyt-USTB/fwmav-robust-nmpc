function model = build_casadi_planner_nlp(cfg)
%BUILD_CASADI_PLANNER_NLP Construct the analytic CasADi NLP.

import casadi.*

n_position = 3*cfg.n_position_coeff*cfg.n_segments;
n_heading = double(cfg.include_heading_decision) ...
    * cfg.n_heading_coeff*cfg.n_segments;
n_variables = n_position+n_heading+cfg.n_segments;
z = MX.sym('z',n_variables,1);

C = cell(cfg.n_segments,1);
for segment = 1:cfg.n_segments
    first = 3*cfg.n_position_coeff*(segment-1)+1;
    last = first+3*cfg.n_position_coeff-1;
    C{segment} = reshape(z(first:last),3,cfg.n_position_coeff);
end

A = cell(cfg.n_segments,1);
if cfg.include_heading_decision
    heading_offset = n_position;
    for segment = 1:cfg.n_segments
        first = heading_offset+cfg.n_heading_coeff*(segment-1)+1;
        last = first+cfg.n_heading_coeff-1;
        A{segment} = z(first:last);
    end
end
duration_offset = n_position+n_heading;
T = z(duration_offset+(1:cfg.n_segments));

objective = 0;
for segment = 1:cfg.n_segments
    snap_quadratic = trace(cfg.objective.W_snap*C{segment} ...
        * cfg.snap_matrix*C{segment}');
    objective = objective + cfg.objective.w_snap ...
        * snap_quadratic/(cfg.objective.snap_scale*T(segment)^7);
    if cfg.include_heading_decision
        yaw_quadratic = A{segment}'*cfg.heading_accel_matrix*A{segment};
        objective = objective + cfg.objective.w_heading ...
            * yaw_quadratic/(cfg.objective.heading_scale*T(segment)^3);
    end
end
objective = objective + cfg.objective.w_time*sum(T) ...
    / cfg.objective.time_scale;

g = MX.zeros(0,1);
lbg = zeros(0,1);
ubg = zeros(0,1);
is_equality = false(0,1);

% Static-hover position endpoint conditions, in physical time.
for r = 0:3
    start_value = symbolic_segment(C{1},T(1),0,r,cfg.position_degree);
    finish_value = symbolic_segment(C{end},T(end),1,r,cfg.position_degree);
    start_target = endpoint_target(cfg.start,r);
    finish_target = endpoint_target(cfg.finish,r);
    [g,lbg,ubg,is_equality] = append_equality( ...
        g,lbg,ubg,is_equality,start_value-start_target);
    [g,lbg,ubg,is_equality] = append_equality( ...
        g,lbg,ubg,is_equality,finish_value-finish_target);
end

% The wall case pins both sides of the interface and enforces continuity
% up to jerk.
for interface = 1:(cfg.n_segments-1)
    waypoint = cfg.interface_waypoints(:,interface);
    left_position = symbolic_segment(C{interface},T(interface),1,0, ...
        cfg.position_degree);
    right_position = symbolic_segment(C{interface+1},T(interface+1),0,0, ...
        cfg.position_degree);
    [g,lbg,ubg,is_equality] = append_equality( ...
        g,lbg,ubg,is_equality,left_position-waypoint);
    [g,lbg,ubg,is_equality] = append_equality( ...
        g,lbg,ubg,is_equality,right_position-waypoint);
    for r = 1:3
        left_value = symbolic_segment(C{interface},T(interface),1,r, ...
            cfg.position_degree);
        right_value = symbolic_segment(C{interface+1},T(interface+1),0,r, ...
            cfg.position_degree);
        [g,lbg,ubg,is_equality] = append_equality( ...
            g,lbg,ubg,is_equality,left_value-right_value);
    end
end

if ~cfg.include_heading_decision
    [g,lbg,ubg,is_equality] = append_equality(g,lbg,ubg,is_equality, ...
        tangent_endpoint_rate(C{1},T(1),0,cfg.position_degree));
    [g,lbg,ubg,is_equality] = append_equality(g,lbg,ubg,is_equality, ...
        tangent_endpoint_rate(C{end},T(end),1,cfg.position_degree));
else
    start_heading = A{1}'*bernstein_basis(0,cfg.heading_degree,0);
    start_heading_rate = A{1}'*bernstein_basis(0,cfg.heading_degree,1) ...
        / T(1);
    finish_heading = A{end}'*bernstein_basis(1,cfg.heading_degree,0);
    finish_heading_rate = A{end}'*bernstein_basis(1,cfg.heading_degree,1) ...
        / T(end);
    [g,lbg,ubg,is_equality] = append_equality(g,lbg,ubg,is_equality, ...
        start_heading-cfg.start.heading);
    [g,lbg,ubg,is_equality] = append_equality(g,lbg,ubg,is_equality, ...
        start_heading_rate-cfg.start.heading_rate);
    [g,lbg,ubg,is_equality] = append_equality(g,lbg,ubg,is_equality, ...
        finish_heading-cfg.finish.heading);
    [g,lbg,ubg,is_equality] = append_equality(g,lbg,ubg,is_equality, ...
        finish_heading_rate-cfg.finish.heading_rate);
    for interface = 1:(cfg.n_segments-1)
        for r = 0:2
            left_value = A{interface}' ...
                * bernstein_basis(1,cfg.heading_degree,r)/T(interface)^r;
            right_value = A{interface+1}' ...
                * bernstein_basis(0,cfg.heading_degree,r)/T(interface+1)^r;
            [g,lbg,ubg,is_equality] = append_equality( ...
                g,lbg,ubg,is_equality,left_value-right_value);
        end
        if isfield(cfg,'enforce_heading_waypoints') ...
                && cfg.enforce_heading_waypoints
            waypoint_value = A{interface}' ...
                * bernstein_basis(1,cfg.heading_degree,0);
            [g,lbg,ubg,is_equality] = append_equality( ...
                g,lbg,ubg,is_equality, ...
                waypoint_value-cfg.heading_waypoints(interface+1));
        end
    end
end

if isfield(cfg,'total_duration')
    [g,lbg,ubg,is_equality] = append_equality( ...
        g,lbg,ubg,is_equality,sum(T)-cfg.total_duration);
end

s = linspace(0,1,cfg.constraint_samples_per_segment);
for segment = 1:cfg.n_segments
    position = symbolic_segment(C{segment},T(segment),s,0, ...
        cfg.position_degree);
    velocity = symbolic_segment(C{segment},T(segment),s,1, ...
        cfg.position_degree);
    acceleration = symbolic_segment(C{segment},T(segment),s,2, ...
        cfg.position_degree);
    jerk = symbolic_segment(C{segment},T(segment),s,3, ...
        cfg.position_degree);

    v_horizontal_sq = velocity(1,:).^2+velocity(2,:).^2;
    v_horizontal_bound = cfg.limits.v_horizontal_max-cfg.mesh_guard.speed;
    v_vertical_bound = cfg.limits.v_vertical_max-cfg.mesh_guard.speed;
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        v_horizontal_sq-v_horizontal_bound^2);
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        velocity(3,:)-v_vertical_bound);
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        -velocity(3,:)-v_vertical_bound);

    a_horizontal_sq = acceleration(1,:).^2+acceleration(2,:).^2;
    a_horizontal_bound = ...
        cfg.limits.a_horizontal_max-cfg.mesh_guard.acceleration;
    a_vertical_bound = ...
        cfg.limits.a_vertical_max-cfg.mesh_guard.acceleration;
    a_total_bound = cfg.limits.a_total_max-cfg.mesh_guard.acceleration;
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        a_horizontal_sq-a_horizontal_bound^2);
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        acceleration(3,:)-a_vertical_bound);
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        -acceleration(3,:)-a_vertical_bound);
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        sum(acceleration.^2,1)-a_total_bound^2);

    specific_force = acceleration+repmat([0;0;cfg.gravity],1,numel(s));
    thrust_sq = cfg.mass^2*sum(specific_force.^2,1);
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        cfg.limits.thrust_min^2-thrust_sq);
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        thrust_sq-cfg.limits.thrust_max^2);

    tilt_expression = specific_force(1,:).^2+specific_force(2,:).^2 ...
        - tan(cfg.limits.tilt_max)^2*specific_force(3,:).^2;
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        tilt_expression);
    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        cfg.limits.specific_force_z_min-specific_force(3,:));

    [g,lbg,ubg,is_equality] = append_inequality(g,lbg,ubg,is_equality, ...
        sum(jerk.^2,1)-cfg.limits.jerk_max^2);

    if cfg.include_heading_decision
        heading_rate_s = A{segment}' ...
            * bernstein_basis(s,cfg.heading_degree,1);
        [g,lbg,ubg,is_equality] = append_inequality( ...
            g,lbg,ubg,is_equality,heading_rate_s.^2 ...
            - cfg.limits.heading_rate_max^2*T(segment)^2);
    else
        horizontal_cross = velocity(1,:).*acceleration(2,:) ...
            - velocity(2,:).*acceleration(1,:);
        [g,lbg,ubg,is_equality] = append_inequality( ...
            g,lbg,ubg,is_equality,horizontal_cross.^2 ...
            - cfg.limits.heading_rate_max^2*v_horizontal_sq.^2);
    end

    obstacle_values = symbolic_obstacle_constraints(position,cfg);
    [g,lbg,ubg,is_equality] = append_inequality( ...
        g,lbg,ubg,is_equality,obstacle_values);
    if isfield(cfg,'ground_min')
        [g,lbg,ubg,is_equality] = append_inequality( ...
            g,lbg,ubg,is_equality,cfg.ground_min-position(3,:));
    end
end

if isfield(cfg,'gates') && ~isempty(cfg.gates)
    for gate_index = 1:numel(cfg.gates)
        gate = cfg.gates(gate_index);
        gate_segments = unique(gate.window_segments(:))';
        for segment = gate_segments
            selected = gate.window_segments == segment;
            gate_s = gate.window_s(selected)';
            position = symbolic_segment(C{segment},T(segment),gate_s,0, ...
                cfg.position_degree);
            delta = position-repmat(gate.center,1,numel(gate_s));
            axial = gate.normal'*delta;
            radial_sq = sum(delta.^2,1)-axial.^2;
            [g,lbg,ubg,is_equality] = append_inequality( ...
                g,lbg,ubg,is_equality,radial_sq-gate.clear_radius^2);
        end
    end
end

lbx = -inf(n_variables,1);
ubx = inf(n_variables,1);
lbx(duration_offset+(1:cfg.n_segments)) = cfg.duration_min;
ubx(duration_offset+(1:cfg.n_segments)) = cfg.duration_max;

model.nlp = struct('x',z,'f',objective,'g',g);
model.lbx = lbx;
model.ubx = ubx;
model.lbg = lbg;
model.ubg = ubg;
model.constraint_is_equality = is_equality;
model.n_variables = n_variables;
model.n_constraints = numel(lbg);
end

function target = endpoint_target(endpoint,r)
switch r
    case 0
        target = endpoint.position;
    case 1
        target = endpoint.velocity;
    case 2
        target = endpoint.acceleration;
    case 3
        target = endpoint.jerk;
end
end

function value = symbolic_segment(C,T,s,r,degree)
value = C*bernstein_basis(s,degree,r)/T^r;
end

function value = tangent_endpoint_rate(C,T,s,degree)
d4 = symbolic_segment(C,T,s,4,degree);
d5 = symbolic_segment(C,T,s,5,degree);
cross_45 = d4(1)*d5(2)-d4(2)*d5(1);
scale = 1+sqrt(sum(d4(1:2).^2))*sqrt(sum(d5(1:2).^2));
value = cross_45/scale;
end

function values = symbolic_obstacle_constraints(position,cfg)
import casadi.*
values = MX.zeros(0,1);
n_samples = size(position,2);
for obstacle = 1:size(cfg.spheres.centers,2)
    delta = position-repmat(cfg.spheres.centers(:,obstacle),1,n_samples);
    radius = cfg.spheres.radii(obstacle)+cfg.obstacle_inflation ...
        + cfg.minimum_clearance+cfg.mesh_guard.clearance;
    values = [values; (radius^2-sum(delta.^2,1))']; %#ok<AGROW>
end
for obstacle = 1:size(cfg.cylinders.centers_xy,2)
    delta = position(1:2,:) ...
        - repmat(cfg.cylinders.centers_xy(:,obstacle),1,n_samples);
    radius = cfg.cylinders.radii(obstacle)+cfg.obstacle_inflation ...
        + cfg.minimum_clearance+cfg.mesh_guard.clearance;
    values = [values; (radius^2-sum(delta.^2,1))']; %#ok<AGROW>
end
for obstacle = 1:size(cfg.boxes.centers,2)
    center = cfg.boxes.centers(:,obstacle);
    half_size = cfg.boxes.half_sizes(:,obstacle) ...
        + cfg.obstacle_inflation+cfg.minimum_clearance ...
        + cfg.mesh_guard.clearance;
    normalized_delta = diag(1./half_size) ...
        * (position-repmat(center,1,n_samples));
    q = normalized_delta.^2;
    p = cfg.smooth_box_power;
    smooth_lower_max = ((sum(q.^p,1)+eps)/(3+eps)).^(1/p);
    values = [values; (1-smooth_lower_max)']; %#ok<AGROW>
end
end

function [g,lbg,ubg,is_equality] = append_equality( ...
    g,lbg,ubg,is_equality,expression)
expression = expression(:);
g = [g;expression];
n = size(expression,1);
lbg = [lbg;zeros(n,1)];
ubg = [ubg;zeros(n,1)];
is_equality = [is_equality;true(n,1)];
end

function [g,lbg,ubg,is_equality] = append_inequality( ...
    g,lbg,ubg,is_equality,expression)
expression = expression(:);
g = [g;expression];
n = size(expression,1);
lbg = [lbg;-inf(n,1)];
ubg = [ubg;zeros(n,1)];
is_equality = [is_equality;false(n,1)];
end
