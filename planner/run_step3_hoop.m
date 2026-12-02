function result = run_step3_hoop
%RUN_STEP3_HOOP Solve and verify the 40 s three-gate traversal trajectory.

script_directory = fileparts(mfilename('fullpath'));
output_directory = fullfile(script_directory,'results');
step2_path = fullfile(output_directory,'step2_obstacle_results.mat');
if ~isfile(step2_path)
    error('Step 2 results are missing. Run run_step2_obstacle_cases first.');
end
step2_data = load(step2_path,'results');
for name = ["sphere","wall"]
    assert(step2_data.results.(char(name)).regression_acceptance.all_passed, ...
        'Step 2 gate is not passed for %s.',name);
end

cfg = planner_config("hoop","four_dimensional");
assert(cfg.yaw_offset_deg == 0, ...
    'The gate mission requires a zero yaw offset.');
assert(abs(cfg.total_duration-40.0) <= eps(40), ...
    'The gate mission requires a 40.000 s total duration.');
assert(abs(sum(cfg.duration_initial)-40.0) <= 1e-12, ...
    'The gate mission requires the uniform 40/15 s initial duration.');
assert(cfg.start.position(3) == 0.30 && cfg.ground_min == 0.15, ...
    'The gate mission requires z_start=0.30 m and z>=0.15 m.');

for solve_index = 1:cfg.gate_max_solves
    fprintf('\nStep 3: gate solve %d of %d with the current window set.\n', ...
        solve_index,cfg.gate_max_solves);
    result = solve_trajectory_case(cfg);
    v = result.verification;
    if ~v.solver_converged
        error('Step 3 solver failed on solve %d: %s.',solve_index, ...
            string(result.solver_stats.return_status));
    end
    print_gate_check(result,solve_index);
    if v.gate_min_margin > 0
        break
    end
    if solve_index == cfg.gate_max_solves
        error(['Step 3 gate verification failed after %d solves: ' ...
            'gate_min_margin_m=%.12g. rho_gate was not relaxed.'], ...
            solve_index,v.gate_min_margin);
    end
    fprintf(['Negative exact gate margin detected. Recomputing the gate ' ...
        'sample window from the current solution before the next solve.\n']);
    cfg = recompute_gate_windows(cfg,result.coefficients);
    cfg.initial_decision = result.decision;
end

acceptance = hoop_acceptance(result);
result.hoop_acceptance = acceptance;
print_acceptance(result,acceptance);
assert(acceptance.all_passed, ...
    'Step 3 failed. The acceptance table above shows which check did not pass.');

write_planner_outputs(result,output_directory);
save(fullfile(output_directory,'step3_hoop_result.mat'),'result','-v7');
fprintf('\nStep 3 passed. The gate-sequence outputs are in results/.\n');
end

function a = hoop_acceptance(result)
v = result.verification;
cfg = result.cfg;
a.solver_converged = v.solver_converged;
a.waypoint_position = v.interior_waypoint_max_position_error <= 1e-6;
a.waypoint_heading = v.interior_waypoint_max_heading_error_deg <= 1e-4;
a.duration = abs(v.total_duration-40.0) <= 1e-6;
a.boundary = v.boundary_max_error <= 1e-8;
a.continuity_position = v.continuity_C3_max_error <= 1e-8;
a.continuity_heading = v.continuity_heading_C2_max_error <= 1e-8;
a.inequality = v.sampled_max_inequality <= 1e-8;
a.equality = v.sampled_max_equality <= 1e-8;
a.ground = v.minimum_height >= cfg.ground_min-1e-8;
a.heading_rate = v.maximum_heading_rate <= ...
    cfg.limits.heading_rate_max+1e-8;
a.gate_margin = v.gate_min_margin > 0;
a.dense_limits = v.passed;
a.all_passed = all(structfun(@(x) logical(x),a));
end

function print_gate_check(result,solve_index)
v = result.verification;
fprintf('\nStep 3 exact gate check -- solve %d\n',solve_index);
for gate_index = 1:numel(v.gates.margin)
    fprintf(['gate_%d segment=%d s_star=%.12g r_perp_m=%.12g ' ...
        'margin_m=%.12g delta_g_m=%.12g window_shrunk=%d\n'], ...
        gate_index,v.gates.segment(gate_index),v.gates.s_star(gate_index), ...
        v.gates.r_perp(gate_index),v.gates.margin(gate_index), ...
        result.cfg.gates(gate_index).window_delta, ...
        result.cfg.gates(gate_index).window_was_shrunk);
end
fprintf('gate_min_margin_m=%.12g\n',v.gate_min_margin);
end

function print_acceptance(result,a)
v = result.verification;
fprintf('\nStep 3 acceptance table -- gate sequence\n');
fprintf('solver_converged                         actual=%g pass=%d\n', ...
    v.solver_converged,a.solver_converged);
fprintf('interior_waypoint_max_position_error_m  actual=%.12g pass=%d\n', ...
    v.interior_waypoint_max_position_error,a.waypoint_position);
fprintf('interior_waypoint_max_heading_error_deg actual=%.12g pass=%d\n', ...
    v.interior_waypoint_max_heading_error_deg,a.waypoint_heading);
fprintf('total_duration_s                        actual=%.12g pass=%d\n', ...
    v.total_duration,a.duration);
fprintf('boundary_max_error                      actual=%.12g pass=%d\n', ...
    v.boundary_max_error,a.boundary);
fprintf('continuity_C3_max_error                 actual=%.12g pass=%d\n', ...
    v.continuity_C3_max_error,a.continuity_position);
fprintf('continuity_heading_C2_max_error         actual=%.12g pass=%d\n', ...
    v.continuity_heading_C2_max_error,a.continuity_heading);
fprintf('sampled_max_inequality                  actual=%.12g pass=%d\n', ...
    v.sampled_max_inequality,a.inequality);
fprintf('sampled_max_equality                    actual=%.12g pass=%d\n', ...
    v.sampled_max_equality,a.equality);
fprintf('minimum_height_m                        actual=%.12g pass=%d\n', ...
    v.minimum_height,a.ground);
fprintf('maximum_heading_rate_radps              actual=%.12g pass=%d\n', ...
    v.maximum_heading_rate,a.heading_rate);
fprintf('gate_min_margin_m                       actual=%.12g pass=%d\n', ...
    v.gate_min_margin,a.gate_margin);
fprintf('dense_all_limits                        actual=%d pass=%d\n', ...
    v.passed,a.dense_limits);
end
