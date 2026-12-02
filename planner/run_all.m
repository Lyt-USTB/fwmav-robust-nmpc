function results = run_all
%RUN_ALL Run planner unit tests and generate all benchmark reference trajectories.

fprintf('Running planner unit tests...\n');
run_planner_unit_tests;

fprintf('\nStage 1: solving path-tangent obstacle reference trajectories...\n');
results.step1 = run_step1_regression;

fprintf('\nStage 2: solving decoupled-heading obstacle trajectories...\n');
results.step2 = run_step2_obstacle_cases;

fprintf('\nStage 3: solving 40 s ring-gate traversal trajectory...\n');
results.step3 = run_step3_hoop;

fprintf('\nAll trajectory generation stages completed successfully.\n');
end
