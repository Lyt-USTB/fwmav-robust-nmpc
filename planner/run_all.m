function results = run_all
%RUN_ALL Reproduce the ordered planner upgrade and all three final cases.

fprintf('Running planner unit tests.\n');
run_planner_unit_tests;

fprintf('\nRunning mandatory Step 1 regression gate.\n');
results.step1 = run_step1_regression;

fprintf('\nRunning Step 2 independent-heading obstacle cases.\n');
results.step2 = run_step2_obstacle_cases;

fprintf('\nRunning Step 3 revised 40 s hoop mission.\n');
results.step3 = run_step3_hoop;

fprintf('\nAll planner steps passed.\n');
end
