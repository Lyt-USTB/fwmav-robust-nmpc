function gate_verification = verify_gate_crossings(C,cfg)
%VERIFY_GATE_CROSSINGS Root-based gate-plane crossing and radial margins.

n_gates = numel(cfg.gates);
gate_verification.segment = zeros(n_gates,1);
gate_verification.s_star = zeros(n_gates,1);
gate_verification.path_coordinate = zeros(n_gates,1);
gate_verification.r_perp = zeros(n_gates,1);
gate_verification.margin = zeros(n_gates,1);
gate_verification.position = zeros(3,n_gates);

for gate_index = 1:n_gates
    gate = cfg.gates(gate_index);
    candidate_path_coordinate = zeros(0,1);
    candidate_segment = zeros(0,1);
    candidate_s = zeros(0,1);
    for segment = 1:cfg.n_segments
        axial_function = @(s) gate.normal'*(evaluate_polynomial_segment( ...
            C(:,:,segment),1,s,0)-gate.center);
        s_scan = linspace(0,1,1001);
        axial = arrayfun(axial_function,s_scan);
        exact_indices = find(abs(axial) <= 1e-11);
        for index = exact_indices
            candidate_segment(end+1,1) = segment; %#ok<AGROW>
            candidate_s(end+1,1) = s_scan(index); %#ok<AGROW>
            candidate_path_coordinate(end+1,1) = ...
                segment-1+s_scan(index); %#ok<AGROW>
        end
        crossings = find(axial(1:end-1).*axial(2:end) < 0);
        for index = crossings
            root = fzero(axial_function,[s_scan(index),s_scan(index+1)]);
            candidate_segment(end+1,1) = segment; %#ok<AGROW>
            candidate_s(end+1,1) = root; %#ok<AGROW>
            candidate_path_coordinate(end+1,1) = segment-1+root; %#ok<AGROW>
        end
    end
    if isempty(candidate_s)
        error('No root of the gate-%d plane equation a(s)=0 was found.', ...
            gate_index);
    end
    [candidate_path_coordinate,unique_indices] = unique( ...
        round(candidate_path_coordinate,12),'stable');
    candidate_segment = candidate_segment(unique_indices);
    candidate_s = candidate_s(unique_indices);
    [~,selected] = min(abs(candidate_path_coordinate ...
        - gate.reference_path_coordinate));
    segment = candidate_segment(selected);
    s_star = candidate_s(selected);
    position = evaluate_polynomial_segment(C(:,:,segment),1,s_star,0);
    delta = position-gate.center;
    radial = (eye(3)-gate.normal*gate.normal')*delta;
    r_perp = norm(radial);
    margin = gate.clear_radius-r_perp;

    gate_verification.segment(gate_index) = segment;
    gate_verification.s_star(gate_index) = s_star;
    gate_verification.path_coordinate(gate_index) = segment-1+s_star;
    gate_verification.r_perp(gate_index) = r_perp;
    gate_verification.margin(gate_index) = margin;
    gate_verification.position(:,gate_index) = position;
end
gate_verification.minimum_margin = min(gate_verification.margin);
end
