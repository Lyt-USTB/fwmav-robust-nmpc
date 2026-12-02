function v = verify_planner_result(result)
%VERIFY_PLANNER_RESULT Dense kinodynamic and clearance verification metrics.

cfg = result.cfg;
C = result.coefficients;
A = result.heading_coefficients;
T = result.durations;
tr = result.trajectory;

boundary_errors = zeros(0,1);
for r = 0:3
    boundary_errors = [boundary_errors; ...
        evaluate_polynomial_segment(C(:,:,1),T(1),0,r)-endpoint(cfg.start,r); ...
        evaluate_polynomial_segment(C(:,:,end),T(end),1,r)-endpoint(cfg.finish,r)]; %#ok<AGROW>
end
if cfg.include_heading_decision
    boundary_errors = [boundary_errors; ...
        evaluate_polynomial_segment(A(:,1)',T(1),0,0)-cfg.start.heading; ...
        evaluate_polynomial_segment(A(:,1)',T(1),0,1)-cfg.start.heading_rate; ...
        evaluate_polynomial_segment(A(:,end)',T(end),1,0)-cfg.finish.heading; ...
        evaluate_polynomial_segment(A(:,end)',T(end),1,1)-cfg.finish.heading_rate];
end
continuity_error = 0;
heading_continuity_error = 0;
for segment = 1:(cfg.n_segments-1)
    for r = 0:3
        mismatch = evaluate_polynomial_segment(C(:,:,segment),T(segment),1,r) ...
            - evaluate_polynomial_segment(C(:,:,segment+1),T(segment+1),0,r);
        continuity_error = max(continuity_error,max(abs(mismatch)));
    end
    if cfg.include_heading_decision
        for r = 0:2
            mismatch = evaluate_polynomial_segment(A(:,segment)',T(segment),1,r) ...
                - evaluate_polynomial_segment(A(:,segment+1)',T(segment+1),0,r);
            heading_continuity_error = max(heading_continuity_error,abs(mismatch));
        end
    end
end

[minimum_clearance,clearance_by_type] = dense_obstacle_clearance( ...
    tr.position,cfg);
v.boundary_max_error = max(abs(boundary_errors),[],'all');
v.continuity_C3_max_error = continuity_error;
v.continuity_heading_C2_max_error = heading_continuity_error;
v.minimum_obstacle_clearance = minimum_clearance;
v.clearance_by_type = clearance_by_type;
v.maximum_horizontal_speed = max(tr.horizontal_speed);
v.maximum_vertical_speed = max(tr.vertical_speed);
v.maximum_total_speed = max(tr.total_speed);
v.maximum_horizontal_acceleration = max(tr.horizontal_acceleration);
v.maximum_vertical_acceleration = max(tr.vertical_acceleration);
v.maximum_total_acceleration = max(tr.total_acceleration);
v.minimum_thrust = min(tr.thrust);
v.maximum_thrust = max(tr.thrust);
v.maximum_tilt = max(tr.tilt);
v.maximum_jerk = max(tr.jerk_norm);
v.maximum_heading_rate = max(abs(tr.psidot));
v.maximum_heading_accel = max(abs(tr.psiddot));
v.minimum_height = min(tr.position(3,:));
v.total_duration = sum(T);
v.segment_durations = T;
v.sampled_max_inequality = result.sampled_max_inequality;
v.sampled_max_equality = result.sampled_max_equality;
v.solver_converged = result.exitflag > 0;

if cfg.include_heading_decision
    v.maximum_heading_tangent_error = NaN;
else
    valid = tr.heading_diagnostics.valid_tangent_mask;
    reference_y = tr.heading_reference_y(1:2,valid);
    tangent = tr.velocity(1:2,valid)./tr.horizontal_speed(valid);
    v.maximum_heading_tangent_error = max(vecnorm(reference_y-tangent,2,1));
end

[v.interior_waypoint_max_position_error, ...
    v.interior_waypoint_max_heading_error_deg] = ...
    interior_waypoint_errors(C,A,T,cfg);

gate_passed = true;
if isfield(cfg,'gates') && ~isempty(cfg.gates)
    v.gates = verify_gate_crossings(C,cfg);
    v.gate_min_margin = v.gates.minimum_margin;
    gate_passed = v.gate_min_margin > 0;
else
    v.gates = struct([]);
    v.gate_min_margin = NaN;
end

tol = 1e-8;
v.passed = v.solver_converged ...
    && v.boundary_max_error <= tol ...
    && v.continuity_C3_max_error <= tol ...
    && v.continuity_heading_C2_max_error <= tol ...
    && v.sampled_max_inequality <= tol ...
    && v.minimum_obstacle_clearance >= cfg.minimum_clearance-tol ...
    && v.maximum_horizontal_speed <= cfg.limits.v_horizontal_max+2e-5 ...
    && v.maximum_vertical_speed <= cfg.limits.v_vertical_max+2e-5 ...
    && v.maximum_horizontal_acceleration <= cfg.limits.a_horizontal_max+2e-5 ...
    && v.maximum_vertical_acceleration <= cfg.limits.a_vertical_max+2e-5 ...
    && v.maximum_total_acceleration <= cfg.limits.a_total_max+2e-5 ...
    && v.minimum_thrust >= cfg.limits.thrust_min-2e-5 ...
    && v.maximum_thrust <= cfg.limits.thrust_max+2e-5 ...
    && v.maximum_tilt <= cfg.limits.tilt_max+2e-5 ...
    && v.maximum_jerk <= cfg.limits.jerk_max+2e-5 ...
    && v.maximum_heading_rate <= cfg.limits.heading_rate_max+5e-3 ...
    && gate_passed;
end

function value = endpoint(data,r)
switch r
    case 0, value = data.position;
    case 1, value = data.velocity;
    case 2, value = data.acceleration;
    case 3, value = data.jerk;
end
end

function [position_error,heading_error_deg] = ...
    interior_waypoint_errors(C,A,T,cfg)
position_error = 0;
heading_error_deg = 0;
for k = 1:(cfg.n_segments-1)
    p = evaluate_polynomial_segment(C(:,:,k),T(k),1,0);
    position_error = max(position_error,norm(p-cfg.interface_waypoints(:,k),inf));
    if cfg.include_heading_decision && isfield(cfg,'enforce_heading_waypoints') ...
            && cfg.enforce_heading_waypoints
        psi = evaluate_polynomial_segment(A(:,k)',T(k),1,0);
        heading_error_deg = max(heading_error_deg, ...
            rad2deg(abs(psi-cfg.heading_waypoints(k+1))));
    end
end
end

function [minimum_clearance,by_type] = dense_obstacle_clearance(position,cfg)
clearances = zeros(0,size(position,2));
labels = strings(0,1);
for obstacle = 1:size(cfg.spheres.centers,2)
    delta = position-cfg.spheres.centers(:,obstacle);
    radius = cfg.spheres.radii(obstacle)+cfg.obstacle_inflation;
    clearances(end+1,:) = sqrt(sum(delta.^2,1))-radius; %#ok<AGROW>
    labels(end+1) = "sphere"; %#ok<AGROW>
end
for obstacle = 1:size(cfg.cylinders.centers_xy,2)
    delta = position(1:2,:)-cfg.cylinders.centers_xy(:,obstacle);
    radius = cfg.cylinders.radii(obstacle)+cfg.obstacle_inflation;
    clearances(end+1,:) = sqrt(sum(delta.^2,1))-radius; %#ok<AGROW>
    labels(end+1) = "cylinder"; %#ok<AGROW>
end
for obstacle = 1:size(cfg.boxes.centers,2)
    half_size = cfg.boxes.half_sizes(:,obstacle)+cfg.obstacle_inflation;
    delta = abs(position-cfg.boxes.centers(:,obstacle))-half_size;
    outside = sqrt(sum(max(delta,0).^2,1));
    inside = min(max(delta,[],1),0);
    clearances(end+1,:) = outside+inside; %#ok<AGROW>
    labels(end+1) = "box"; %#ok<AGROW>
end
if isempty(clearances)
    minimum_clearance = inf;
    by_type = struct;
    return
end
minimum_clearance = min(clearances,[],'all');
by_type = struct;
unique_labels = unique(labels);
for index = 1:numel(unique_labels)
    label = unique_labels(index);
    by_type.(char(label)) = min(clearances(labels==label,:),[],'all');
end
end
