function cfg = planner_config(case_name,formulation)
%PLANNER_CONFIG Configuration for differential-flatness trajectory generation cases.

arguments
    case_name (1,1) string
    formulation (1,1) string = "step1_tangent"
end

cfg.name = lower(case_name);
cfg.formulation = lower(formulation);
if cfg.name == "hoop"
    cfg.position_degree = 7;
else
    cfg.position_degree = 12;
end
cfg.heading_degree = 7;
cfg.n_position_coeff = cfg.position_degree+1;
cfg.n_heading_coeff = cfg.heading_degree+1;
cfg.include_heading_decision = cfg.formulation ~= "step1_tangent";
cfg.mass = 0.1026;
cfg.gravity = 9.81;

% The obstacle-case limits are taken verbatim from the reference seeds.
cfg.limits.v_horizontal_max = 5.0;
cfg.limits.v_vertical_max = 2.0;
cfg.limits.a_horizontal_max = 2.0;
cfg.limits.a_vertical_max = 1.2;
cfg.limits.a_total_max = 2.2;
cfg.limits.thrust_min = 0.85;
cfg.limits.thrust_max = 1.30;
cfg.limits.tilt_max = deg2rad(30);
cfg.limits.jerk_max = 5.0;
cfg.limits.heading_rate_max = 1.0;
cfg.limits.specific_force_z_min = 0.05*cfg.gravity;
cfg.heading_speed_epsilon = 1e-9;

cfg.constraint_samples_per_segment = 161;
cfg.dense_time_step = 0.005;
cfg.obstacle_inflation = 0.50;
cfg.minimum_clearance = 0.10;
cfg.mesh_guard.speed = 1e-3;
cfg.mesh_guard.acceleration = 1e-3;
cfg.mesh_guard.clearance = 1e-2;
cfg.smooth_box_power = 10;

cfg.objective.w_snap = 1.0;
cfg.objective.w_heading = 0.0;
cfg.objective.W_snap = eye(3);
cfg.snap_matrix = bernstein_derivative_gramian(cfg.position_degree,4);
cfg.heading_accel_matrix = ...
    bernstein_derivative_gramian(cfg.heading_degree,2);

cfg.start.position = [0;10;0];
cfg.start.velocity = zeros(3,1);
cfg.start.acceleration = zeros(3,1);
cfg.start.jerk = zeros(3,1);
cfg.finish.position = [10;0;10];
cfg.finish.velocity = zeros(3,1);
cfg.finish.acceleration = zeros(3,1);
cfg.finish.jerk = zeros(3,1);

switch cfg.name
    case "sphere"
        cfg.n_segments = 1;
        cfg.duration_initial = 11.0;
        cfg.duration_min = 10.0;
        cfg.duration_max = 25.0;
        cfg.interface_waypoints = zeros(3,0);
        cfg.initial_bump = 1.2*[-2;-2;2];
        cfg.objective.w_time = 40.0;
        cfg.objective.W_snap = eye(3);
        cfg.objective.normalization_duration = cfg.duration_initial;
        cfg.objective.normalization_W_snap = eye(3);
        cfg.spheres.centers = [8,8,5;2,1,3;8,1.5,7;2,9,4]';
        cfg.spheres.radii = [1.5,2.5,1.8,2.0];
        cfg.cylinders.centers_xy = [5;5];
        cfg.cylinders.radii = 2.0;
        cfg.boxes.centers = zeros(3,0);
        cfg.boxes.half_sizes = zeros(3,0);
    case "wall"
        cfg.n_segments = 2;
        cfg.duration_initial = [5.5;5.5];
        cfg.duration_min = [4;4];
        cfg.duration_max = [15;15];
        cfg.interface_waypoints = [5;5;5];
        cfg.initial_bump = [-1,1;-1.2,1.2;1.4,-1.4];
        cfg.objective.w_time = 5.0;
        cfg.objective.W_snap = diag([1.3,1.3,0.2]);
        cfg.objective.normalization_duration = 6.0*1.08^4*ones(2,1);
        cfg.objective.normalization_W_snap = eye(3);
        cfg.spheres.centers = zeros(3,0);
        cfg.spheres.radii = zeros(1,0);
        cfg.cylinders.centers_xy = zeros(2,0);
        cfg.cylinders.radii = zeros(1,0);
        primitives = [5,5,1.5,1,6.5,1.5;5,1,5.5,1,2.5,5.5; ...
            5,10,5.5,1,1.5,5.5;5,5,8.5,1,6.5,2.5];
        cfg.boxes.centers = primitives(:,1:3)';
        cfg.boxes.half_sizes = primitives(:,4:6)';
    case "hoop"
        if ~cfg.include_heading_decision
            error('The hoop case requires the four-dimensional formulation.');
        end
        data = hoop_waypoint_data;
        cfg.waypoint_source = data;
        cfg.n_segments = 15;
        cfg.start.position = data.positions(:,1);
        cfg.finish.position = data.positions(:,end);
        cfg.interface_waypoints = data.positions(:,2:end-1);
        cfg.duration_initial = (40/15)*ones(cfg.n_segments,1);
        cfg.duration_min = 1.2*ones(cfg.n_segments,1);
        cfg.duration_max = 6.0*ones(cfg.n_segments,1);
        cfg.total_duration = 40.0;
        cfg.initial_bump = zeros(3,cfg.n_segments);
        cfg.constraint_samples_per_segment = 61;
        cfg.ground_min = 0.15;
        cfg.objective.w_time = 1.0;
        cfg.objective.W_snap = eye(3);
        cfg.objective.normalization_duration = cfg.duration_initial;
        cfg.objective.normalization_W_snap = eye(3);
        cfg.limits.v_horizontal_max = 3.0;
        cfg.limits.v_vertical_max = 1.5;
        cfg.limits.a_horizontal_max = 3.0;
        cfg.limits.a_vertical_max = 2.0;
        cfg.limits.a_total_max = 3.5;
        cfg.limits.thrust_min = 0.60;
        cfg.limits.thrust_max = 1.60;
        cfg.limits.tilt_max = deg2rad(35);
        cfg.limits.jerk_max = 8.0;
        cfg.limits.heading_rate_max = 2.0;
        cfg.mesh_guard.speed = 0;
        cfg.mesh_guard.acceleration = 0;
        cfg.mesh_guard.clearance = 0;
        cfg.minimum_clearance = 0;
        cfg.obstacle_inflation = 0;
        cfg.spheres.centers = zeros(3,0);
        cfg.spheres.radii = zeros(1,0);
        cfg.cylinders.centers_xy = zeros(2,0);
        cfg.cylinders.radii = zeros(1,0);
        cfg.boxes.centers = zeros(3,0);
        cfg.boxes.half_sizes = zeros(3,0);
        cfg.obstacles = struct('type',{},'parameters',{});
        gate_centers = [-0.857,-0.954,1.054; ...
             0.647, 0.944,0.549; ...
            -0.060,-0.400,0.825]';
        gate_radii = [0.75,0.50,0.75];
        cfg.gate_clearance = 0.15;
        cfg.gate_window_delta = 0.245;
        cfg.gate_window_min_samples = 5;
        cfg.gate_max_solves = 3;
        cfg.gates = struct([]);
        for gate_index = 1:3
            cfg.gates(gate_index).center = gate_centers(:,gate_index);
            cfg.gates(gate_index).radius = gate_radii(gate_index);
            cfg.gates(gate_index).clear_radius = ...
                gate_radii(gate_index)-cfg.gate_clearance;
            cfg.gates(gate_index).window_delta = cfg.gate_window_delta;
            cfg.gates(gate_index).window_was_shrunk = false;
        end
    otherwise
        error("Unknown planner case '%s'.",cfg.name);
end

cfg.duration_initial = cfg.duration_initial(:);
cfg.duration_min = cfg.duration_min(:);
cfg.duration_max = cfg.duration_max(:);

if cfg.name ~= "hoop"
    waypoints = [cfg.start.position,cfg.interface_waypoints,cfg.finish.position];
    delta = diff(waypoints,1,2);
    horizontal_distance = hypot(delta(1,:),delta(2,:));
    vertical_distance = abs(delta(3,:));
    total_distance = sqrt(sum(delta.^2,1));
    kinematic_lower_bound = max([ ...
        horizontal_distance/cfg.limits.v_horizontal_max; ...
        vertical_distance/cfg.limits.v_vertical_max; ...
        2*sqrt(horizontal_distance/cfg.limits.a_horizontal_max); ...
        2*sqrt(vertical_distance/cfg.limits.a_vertical_max); ...
        2*sqrt(total_distance/cfg.limits.a_total_max)],[],1)';
    cfg.duration_min = max(cfg.duration_min,kinematic_lower_bound);
    cfg.duration_initial = max(cfg.duration_initial,cfg.duration_min);
end
if any(cfg.duration_min > cfg.duration_max)
    error('Duration upper bound is below a kinematic lower bound.');
end

if cfg.include_heading_decision
    % Fixed, continuously unwrapped endpoint values from the corresponding
    % path-tangent headings of each obstacle case.
    switch cfg.name
        case "sphere"
            cfg.start.heading = -3.120252409504615;
            cfg.finish.heading = -1.376238880634247;
        case "wall"
            cfg.start.heading = -3.058176551160449;
            cfg.finish.heading = 2.935761149863752-2*pi;
        case "hoop"
            cfg.start.heading = data.paper_yaw_rad(1);
            cfg.finish.heading = data.paper_yaw_rad(end);
    end
    cfg.start.heading_rate = 0;
    cfg.finish.heading_rate = 0;
    if cfg.name == "hoop"
        cfg.enforce_heading_waypoints = true;
        cfg.heading_waypoints = data.paper_yaw_rad(:);
        cfg.heading_seed_waypoints = cfg.heading_waypoints;
        cfg.yaw_offset_deg = data.yaw_offset_deg;
    else
        cfg.enforce_heading_waypoints = false;
        time_fraction = [0;cumsum(cfg.duration_initial)] ...
            / sum(cfg.duration_initial);
        cfg.heading_seed_waypoints = cfg.start.heading ...
            + (cfg.finish.heading-cfg.start.heading)*time_fraction;
    end
    cfg.objective.w_heading = 0.2;
end

z0 = initial_planner_decision(cfg);
[C0,A0,T0] = unpack_planner_decision(z0,cfg);
cfg.objective.snap_scale = max(integrated_snap_cost(C0, ...
    cfg.objective.normalization_duration,cfg.snap_matrix, ...
    cfg.objective.normalization_W_snap),1e-12);
cfg.objective.time_scale = sum(cfg.objective.normalization_duration);
if cfg.include_heading_decision
    cfg.objective.heading_scale = max(integrated_heading_cost( ...
        A0,T0,cfg.heading_accel_matrix),1e-12);
else
    cfg.objective.heading_scale = 1.0;
end
if cfg.name == "hoop"
    cfg = initialize_gate_windows(cfg,C0);
end
end

function value = integrated_snap_cost(C,T,H,W)
value = 0;
for segment = 1:size(C,3)
    value = value + trace(W*C(:,:,segment)*H*C(:,:,segment)') ...
        / T(segment)^7;
end
end

function value = integrated_heading_cost(A,T,H)
value = 0;
for segment = 1:size(A,2)
    value = value + A(:,segment)'*H*A(:,segment)/T(segment)^3;
end
end
