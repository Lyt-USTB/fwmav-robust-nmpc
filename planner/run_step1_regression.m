function results = run_step1_regression
%RUN_STEP1_REGRESSION Solve and verify path-tangent obstacle reference trajectories.

script_directory = fileparts(mfilename('fullpath'));
output_directory = fullfile(script_directory,'results','step1_regression');
baseline_directory = fullfile(script_directory,'seeds');
if ~isfolder(output_directory)
    mkdir(output_directory);
end
run_planner_unit_tests;

case_names = ["sphere","wall"];
results = struct;
all_passed = true;
for case_index = 1:numel(case_names)
    name = case_names(case_index);
    fprintf('\nStep 1: solving %s with CasADi and IPOPT...\n',name);
    cfg = planner_config(name,"step1_tangent");
    baseline_result_path = fullfile(baseline_directory, ...
        char(name+'_planning_result.mat'));
    cfg.initial_decision = load_baseline_decision(baseline_result_path,name);
    result = solve_trajectory_case(cfg);
    write_planner_outputs(result,output_directory);
    baseline = read_metric_csv(fullfile(baseline_directory, ...
        char(name+'_verification_metrics.csv')));
    acceptance = regression_acceptance(result,baseline);
    result.regression_acceptance = acceptance;
    results.(char(name)) = result;
    all_passed = all_passed && acceptance.all_passed;
    print_acceptance(name,result,baseline,acceptance);
end
save(fullfile(output_directory,'step1_regression_results.mat'),'results','-v7');
assert(all_passed, ...
    'Step 1 regression failed; the step 2 cases build on its result.');
fprintf('\nStep 1 passed for the spherical and wall cases.\n');
end

function decision = load_baseline_decision(source_path,name)
% The HDF5 library CasADi bundles cannot open a v7.3 MAT under a path with
% non-ASCII characters, so the seed is read from a copy in tempdir.
temporary_path = fullfile(tempdir,char('planner_step1_'+name+'_seed.mat'));
copyfile(source_path,temporary_path,'f');
cleanup = onCleanup(@() delete_if_present(temporary_path)); %#ok<NASGU>
data = load(temporary_path,'result');
decision = data.result.decision(:);
end

function delete_if_present(path)
if isfile(path)
    delete(path);
end
end

function metrics = read_metric_csv(path)
data = readtable(path,'TextType','string');
metrics = struct;
for k = 1:height(data)
    metrics.(char(data.metric_name(k))) = data.metric_value(k);
end
end

function a = regression_acceptance(result,b)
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
a.continuity = v.continuity_C3_max_error <= 1e-8;
a.inequality = v.sampled_max_inequality <= 1e-8;
a.all_passed = all(structfun(@(x) logical(x),a));
end

function print_acceptance(name,result,b,a)
v = result.verification;
fprintf('\nStep 1 acceptance table -- %s\n',name);
fprintf('solver_converged                    baseline=%g new=%g pass=%d\n', ...
    b.solver_converged,v.solver_converged,a.solver_converged);
fprintf('total_duration_s                    baseline=%.12g new=%.12g pass=%d\n', ...
    b.total_duration_s,v.total_duration,a.duration);
fprintf('minimum_obstacle_clearance_m        baseline=%.12g new=%.12g pass=%d\n', ...
    b.minimum_obstacle_clearance_m,v.minimum_obstacle_clearance,a.clearance);
fprintf('maximum_horizontal_speed_mps        baseline=%.12g new=%.12g pass=%d\n', ...
    b.maximum_horizontal_speed_mps,v.maximum_horizontal_speed,a.horizontal_speed);
fprintf('maximum_vertical_speed_mps          baseline=%.12g new=%.12g pass=%d\n', ...
    b.maximum_vertical_speed_mps,v.maximum_vertical_speed,a.vertical_speed);
fprintf('minimum_thrust_N / maximum_thrust_N baseline=%.12g/%.12g new=%.12g/%.12g pass=%d\n', ...
    b.minimum_thrust_N,b.maximum_thrust_N,v.minimum_thrust,v.maximum_thrust,a.thrust);
fprintf('maximum_heading_rate_radps          baseline=%.12g new=%.12g pass=%d\n', ...
    b.maximum_heading_rate_radps,v.maximum_heading_rate,a.heading_rate);
fprintf('boundary_max_error                  baseline=%.12g new=%.12g pass=%d\n', ...
    b.boundary_max_error,v.boundary_max_error,a.boundary);
fprintf('continuity_C3_max_error             baseline=%.12g new=%.12g pass=%d\n', ...
    b.continuity_C3_max_error,v.continuity_C3_max_error,a.continuity);
fprintf('sampled_max_inequality              baseline=%.12g new=%.12g pass=%d\n', ...
    b.sampled_max_inequality,v.sampled_max_inequality,a.inequality);
end
