function results = run_step2_obstacle_cases
%RUN_STEP2_OBSTACLE_CASES Solve and verify 4-D flat-output obstacle trajectories.

script_directory = fileparts(mfilename('fullpath'));
output_directory = fullfile(script_directory,'results');
step1_path = fullfile(output_directory,'step1_regression', ...
    'step1_regression_results.mat');
baseline_directory = fullfile(script_directory,'seeds');
if ~isfile(step1_path)
    error('Step 1 results are missing. Run run_step1_regression first.');
end
step1_data = load(step1_path,'results');
for name = ["sphere","wall"]
    assert(step1_data.results.(char(name)).regression_acceptance.all_passed, ...
        'Step 1 gate is not passed for %s.',name);
end

case_names = ["sphere","wall"];
results = struct;
all_passed = true;
for case_index = 1:numel(case_names)
    name = case_names(case_index);
    fprintf('\nStep 2: solving %s with independent heading...\n',name);
    cfg = planner_config(name,"four_dimensional");
    step1_result = step1_data.results.(char(name));
    seed = initial_planner_decision(cfg);
    [~,A0,~] = unpack_planner_decision(seed,cfg);
    cfg.initial_decision = [step1_result.coefficients(:); ...
        A0(:);step1_result.durations(:)];
    result = solve_trajectory_case(cfg);
    baseline = read_metric_csv(fullfile(baseline_directory, ...
        char(name+'_verification_metrics.csv')));
    acceptance = obstacle_acceptance(result,baseline);
    result.regression_acceptance = acceptance;
    results.(char(name)) = result;
    write_planner_outputs(result,output_directory);
    print_acceptance(name,result,baseline,acceptance);
    all_passed = all_passed && acceptance.all_passed;
end
save(fullfile(output_directory,'step2_obstacle_results.mat'),'results','-v7');
assert(all_passed, ...
    'Step 2 failed; the step 3 gate sequence builds on its result.');
fprintf('\nStep 2 passed for the spherical and wall cases.\n');
end

function metrics = read_metric_csv(path)
data = readtable(path,'TextType','string');
metrics = struct;
for k = 1:height(data)
    metrics.(char(data.metric_name(k))) = data.metric_value(k);
end
end

function a = obstacle_acceptance(result,b)
v = result.verification;
a.solver_converged = v.solver_converged;
a.duration = abs(v.total_duration-b.total_duration_s) ...
    <= 0.005*b.total_duration_s;
a.clearance = v.minimum_obstacle_clearance >= 0.10;
a.horizontal_speed = abs(v.maximum_horizontal_speed ...
    - b.maximum_horizontal_speed_mps) <= 0.03*b.maximum_horizontal_speed_mps;
a.vertical_speed = v.maximum_vertical_speed <= 2.0;
a.thrust = v.minimum_thrust >= 0.85 && v.maximum_thrust <= 1.30;
a.heading_rate = v.maximum_heading_rate <= result.cfg.limits.heading_rate_max;
a.boundary = v.boundary_max_error <= 1e-8;
a.continuity_position = v.continuity_C3_max_error <= 1e-8;
a.continuity_heading = v.continuity_heading_C2_max_error <= 1e-8;
a.inequality = v.sampled_max_inequality <= 1e-8;
a.all_passed = all(structfun(@(x) logical(x),a));
end

function print_acceptance(name,result,b,a)
v = result.verification;
fprintf('\nStep 2 acceptance table -- %s\n',name);
fprintf('solver_converged                    new=%g pass=%d\n', ...
    v.solver_converged,a.solver_converged);
fprintf('total_duration_s                    baseline=%.12g new=%.12g pass=%d\n', ...
    b.total_duration_s,v.total_duration,a.duration);
fprintf('minimum_obstacle_clearance_m        baseline=%.12g new=%.12g pass=%d\n', ...
    b.minimum_obstacle_clearance_m,v.minimum_obstacle_clearance,a.clearance);
fprintf('maximum_horizontal_speed_mps        baseline=%.12g new=%.12g pass=%d\n', ...
    b.maximum_horizontal_speed_mps,v.maximum_horizontal_speed,a.horizontal_speed);
fprintf('maximum_vertical_speed_mps          baseline=%.12g new=%.12g pass=%d\n', ...
    b.maximum_vertical_speed_mps,v.maximum_vertical_speed,a.vertical_speed);
fprintf('minimum_thrust_N / maximum_thrust_N new=%.12g/%.12g pass=%d\n', ...
    v.minimum_thrust,v.maximum_thrust,a.thrust);
fprintf('maximum_heading_rate_radps          new=%.12g pass=%d\n', ...
    v.maximum_heading_rate,a.heading_rate);
fprintf('maximum_heading_accel_radps2        new=%.12g\n',v.maximum_heading_accel);
fprintf('boundary_max_error                  new=%.12g pass=%d\n', ...
    v.boundary_max_error,a.boundary);
fprintf('continuity_C3_max_error             new=%.12g pass=%d\n', ...
    v.continuity_C3_max_error,a.continuity_position);
fprintf('continuity_heading_C2_max_error     new=%.12g pass=%d\n', ...
    v.continuity_heading_C2_max_error,a.continuity_heading);
fprintf('sampled_max_inequality              new=%.12g pass=%d\n', ...
    v.sampled_max_inequality,a.inequality);
end
