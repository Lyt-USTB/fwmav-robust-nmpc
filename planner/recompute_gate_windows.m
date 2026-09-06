function cfg = recompute_gate_windows(cfg,C_reference)
%RECOMPUTE_GATE_WINDOWS Rebuild each gate's local sample window.

s_grid = linspace(0,1,cfg.constraint_samples_per_segment);
n_per_segment = numel(s_grid);
n_total = cfg.n_segments*n_per_segment;
segments = zeros(n_total,1);
sample_indices = zeros(n_total,1);
s_values = zeros(n_total,1);
waypoint_indices = zeros(n_total,1);
positions = zeros(3,n_total);
cursor = 0;
for segment = 1:cfg.n_segments
    indices = cursor+(1:n_per_segment);
    segments(indices) = segment;
    sample_indices(indices) = (1:n_per_segment)';
    s_values(indices) = s_grid';
    waypoint_indices(indices(1)) = segment;
    waypoint_indices(indices(end)) = segment+1;
    positions(:,indices) = evaluate_polynomial_segment( ...
        C_reference(:,:,segment),1,s_grid,0);
    cursor = cursor+n_per_segment;
end

for gate_index = 1:numel(cfg.gates)
    gate = cfg.gates(gate_index);
    if ~isfield(gate,'window_delta') || isempty(gate.window_delta)
        gate.window_delta = cfg.gate_window_delta;
    end
    delta_position = positions-gate.center;
    axial = gate.normal'*delta_position;
    radial_sq = max(sum(delta_position.^2,1)-axial.^2,0);
    radial = sqrt(radial_sq);
    distance_to_center = sqrt(sum(delta_position.^2,1));
    [minimum_center_distance,q_star] = min(distance_to_center);
    assert(minimum_center_distance <= gate.radius, ...
        ['Gate %d initial curve does not pass within its physical radius: ' ...
        'minimum center distance %.6f m > R_gate %.6f m.'], ...
        gate_index,minimum_center_distance,gate.radius);
    fprintf(['Gate %d self-check passed: q* center distance ' ...
        '%.6f m <= R_gate %.6f m.\n'],gate_index, ...
        minimum_center_distance,gate.radius);
    [~,candidate_order] = sort(distance_to_center,'ascend');
    diagnostic_count = min(5,numel(candidate_order));
    diagnostic_indices = candidate_order(1:diagnostic_count);
    fprintf(['Gate %d q* candidates ' ...
        '(global,segment,s,distance,|a0|,r_perp):'],gate_index);
    for diagnostic_index = diagnostic_indices
        fprintf(' (%d,%d,%.4f,%.6f,%.6f,%.6f)',diagnostic_index, ...
            segments(diagnostic_index),s_values(diagnostic_index), ...
            distance_to_center(diagnostic_index), ...
            abs(axial(diagnostic_index)),radial(diagnostic_index));
    end
    fprintf('\n');

    [selected,left_index,right_index] = local_branch( ...
        axial,q_star,gate.window_delta,cfg.gate_window_min_samples);
    [violating_fixed,fixed_waypoints] = fixed_waypoint_conflicts( ...
        selected,waypoint_indices,radial,gate.clear_radius);

    if ~isempty(violating_fixed)
        exclusion_axis = min(abs(axial(violating_fixed)));
        exclusion_epsilon = max(1e-10,1e-9*exclusion_axis);
        candidate_delta = exclusion_axis-exclusion_epsilon;
        gate.window_delta = max(0.10,min(gate.window_delta,candidate_delta));
        gate.window_was_shrunk = true;
        [selected,left_index,right_index] = local_branch( ...
            axial,q_star,gate.window_delta,cfg.gate_window_min_samples);
        [remaining_conflicts,fixed_waypoints] = fixed_waypoint_conflicts( ...
            selected,waypoint_indices,radial,gate.clear_radius);
        if ~isempty(remaining_conflicts)
            conflict_waypoints = unique(waypoint_indices(remaining_conflicts));
            error(['Gate %d remains structurally infeasible at ' ...
                'delta_g=%.6f m; violating fixed waypoint indices: %s.'], ...
                gate_index,gate.window_delta,mat2str(conflict_waypoints'));
        end
        fprintf(['Gate %d window shrink: delta_g %.6f -> %.6f m ' ...
            'to exclude a fixed waypoint violating the clearance radius.\n'], ...
            gate_index,cfg.gate_window_delta,gate.window_delta);
    else
        gate.window_was_shrunk = isfield(gate,'window_was_shrunk') ...
            && gate.window_was_shrunk;
    end

    gate.window_global_indices = selected(:);
    gate.window_global_interval = [left_index,right_index];
    gate.window_segments = segments(selected);
    gate.window_sample_indices = sample_indices(selected);
    gate.window_s = s_values(selected);
    gate.window_reference_axial = axial(selected)';
    gate.window_reference_radial = radial(selected)';
    gate.window_fixed_waypoints = fixed_waypoints(:)';
    gate.q_star_global_index = q_star;
    gate.q_star_segment = segments(q_star);
    gate.q_star_sample_index = sample_indices(q_star);
    gate.q_star_s = s_values(q_star);
    gate.reference_path_coordinate = segments(q_star)-1+s_values(q_star);
    cfg.gates(gate_index).window_delta = gate.window_delta;
    cfg.gates(gate_index).window_was_shrunk = gate.window_was_shrunk;
    cfg.gates(gate_index).window_global_indices = gate.window_global_indices;
    cfg.gates(gate_index).window_global_interval = gate.window_global_interval;
    cfg.gates(gate_index).window_segments = gate.window_segments;
    cfg.gates(gate_index).window_sample_indices = gate.window_sample_indices;
    cfg.gates(gate_index).window_s = gate.window_s;
    cfg.gates(gate_index).window_reference_axial = gate.window_reference_axial;
    cfg.gates(gate_index).window_reference_radial = gate.window_reference_radial;
    cfg.gates(gate_index).window_fixed_waypoints = gate.window_fixed_waypoints;
    cfg.gates(gate_index).q_star_global_index = gate.q_star_global_index;
    cfg.gates(gate_index).q_star_segment = gate.q_star_segment;
    cfg.gates(gate_index).q_star_sample_index = gate.q_star_sample_index;
    cfg.gates(gate_index).q_star_s = gate.q_star_s;
    cfg.gates(gate_index).reference_path_coordinate = ...
        gate.reference_path_coordinate;

    if isempty(fixed_waypoints)
        fixed_text = 'none';
    else
        fixed_text = mat2str(fixed_waypoints(:)');
    end
    fprintf(['Gate %d window iteration %d: global indices [%d,%d], ' ...
        '%d samples; |a0|=[%.6f,%.6f] m; r_perp=[%.6f,%.6f] m; ' ...
        'fixed waypoints=%s; delta_g=%.6f m.\n'], ...
        gate_index,cfg.gate_window_iteration,left_index,right_index, ...
        numel(selected),min(abs(axial(selected))),max(abs(axial(selected))), ...
        min(radial(selected)),max(radial(selected)),fixed_text, ...
        gate.window_delta);
end
cfg.gate_window_iteration = cfg.gate_window_iteration+1;
end

function [selected,left_index,right_index] = local_branch( ...
    axial,q_star,window_delta,minimum_samples)
inside = abs(axial) <= window_delta;
if ~inside(q_star)
    error('The gate reference sample q* is outside its axial window.');
end
left_index = q_star;
right_index = q_star;
while left_index > 1 && inside(left_index-1)
    left_index = left_index-1;
end
while right_index < numel(inside) && inside(right_index+1)
    right_index = right_index+1;
end

% Lower protection: expand locally and symmetrically by global sequence.
while right_index-left_index+1 < minimum_samples
    if left_index > 1
        left_index = left_index-1;
    end
    if right_index-left_index+1 >= minimum_samples
        break
    end
    if right_index < numel(inside)
        right_index = right_index+1;
    end
    if left_index == 1 && right_index == numel(inside)
        break
    end
end
selected = (left_index:right_index)';
end

function [violating_indices,fixed_waypoints] = fixed_waypoint_conflicts( ...
    selected,waypoint_indices,radial,clear_radius)
fixed_sample_indices = selected(waypoint_indices(selected) > 0);
fixed_waypoints = unique(waypoint_indices(fixed_sample_indices));
violating_indices = fixed_sample_indices( ...
    radial(fixed_sample_indices) > clear_radius+1e-12);
end
