function cfg = initialize_gate_windows(cfg,C_reference)
%INITIALIZE_GATE_WINDOWS Fix gate normals from the initial curve and window it.

for gate_index = 1:numel(cfg.gates)
    center = cfg.gates(gate_index).center;
    best_distance_sq = inf;
    best_segment = NaN;
    best_s = NaN;
    for segment = 1:cfg.n_segments
        objective = @(s) sum((evaluate_polynomial_segment( ...
            C_reference(:,:,segment),1,s,0)-center).^2);
        options = optimset('TolX',1e-13,'Display','off');
        [candidate_s,candidate_distance_sq] = fminbnd(objective,0,1,options);
        if candidate_distance_sq < best_distance_sq
            best_distance_sq = candidate_distance_sq;
            best_segment = segment;
            best_s = candidate_s;
        end
    end
    tangent = evaluate_polynomial_segment( ...
        C_reference(:,:,best_segment),1,best_s,1);
    if norm(tangent) <= 1e-10
        error('Gate %d initial-curve tangent is numerically zero.',gate_index);
    end
    cfg.gates(gate_index).normal = tangent/norm(tangent);
    cfg.gates(gate_index).reference_segment = best_segment;
    cfg.gates(gate_index).reference_s = best_s;
    cfg.gates(gate_index).reference_path_coordinate = best_segment-1+best_s;
    cfg.gates(gate_index).reference_center_distance = sqrt(best_distance_sq);
end
cfg.gate_window_iteration = 0;
cfg = recompute_gate_windows(cfg,C_reference);
end
