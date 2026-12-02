function summary_table = run_benchmarks(options)
%RUN_BENCHMARKS Reproduce the four-scenario tracking benchmark comparison.
%   summary_table = run_benchmarks() runs PID, MPC, NMPC, and DOB-NMPC
%   across all four simulation scenarios (sphere, wall, figure8, spiral)
%   using paper_configuration, saves the run artifacts under
%   simulation/results/, indexes them into summary_tracking.csv, and
%   returns a formatted metrics table.
%
%   Name-Value Arguments:
%     Scenarios       - String array of scenarios to evaluate.
%     Controllers     - String array of controllers to evaluate.
%     RandomSeed      - Random seed passed to paper_configuration (default: 31031).
%     EnableJIT       - Enable CasADi C codegen JIT compilation (default: false).
%     GenerateFigures - Generate planner and tracking figures after running
%                       all 16 benchmark cases (default: false).

arguments
    options.Scenarios (1,:) string ...
        {mustBeMember(options.Scenarios,["sphere","wall","figure8","spiral"])} = ...
        ["sphere","wall","figure8","spiral"]
    options.Controllers (1,:) string ...
        {mustBeMember(options.Controllers,["PID","MPC","NMPC","DOBNMPC"])} = ...
        ["PID","MPC","NMPC","DOBNMPC"]
    options.RandomSeed (1,1) double {mustBeFinite} = 31031
    options.EnableJIT (1,1) logical = false
    options.GenerateFigures (1,1) logical = false
end

repo_root = fileparts(mfilename('fullpath'));
addpath(fullfile(repo_root,'planner'));
addpath(fullfile(repo_root,'simulation'));
addpath(fullfile(repo_root,'simulation','aero'));

n_runs = numel(options.Scenarios) * numel(options.Controllers);
scenario_col = strings(n_runs,1);
controller_col = strings(n_runs,1);
pos_rmse_col = nan(n_runs,1);
att_rmse_col = nan(n_runs,1);
yaw_rmse_col = nan(n_runs,1);
clearance_col = nan(n_runs,1);

row = 0;
for s = options.Scenarios
    for c = options.Controllers
        row = row + 1;
        cfg_opts = paper_configuration(s,c,options.RandomSeed);
        cfg_opts.casadi_codegen_jit = options.EnableJIT;
        res = run_tracking_simulation(s,c,cfg_opts);

        scenario_col(row) = s;
        controller_col(row) = c;
        pos_rmse_col(row) = res.metrics.position_rmse_m;
        att_rmse_col(row) = res.metrics.attitude_rmse_deg;
        yaw_rmse_col(row) = res.metrics.heading_rmse_deg;
        clearance_col(row) = res.metrics.minimum_obstacle_clearance_m;

        fprintf('[%2d/%2d] %-8s %-8s | Pos RMSE = %.4f m | Att RMSE = %.2f deg | Yaw RMSE = %.2f deg\n', ...
            row,n_runs,s,c,pos_rmse_col(row),att_rmse_col(row),yaw_rmse_col(row));
    end
end

summary_table = table(scenario_col,controller_col,pos_rmse_col, ...
    att_rmse_col,yaw_rmse_col,clearance_col, ...
    'VariableNames',{'Scenario','Controller','PositionRMSE_m', ...
    'AttitudeRMSE_deg','HeadingRMSE_deg','MinClearance_m'});

summary_csv = make_tracking_summary();
if options.GenerateFigures
    all_scenes = all(ismember(["sphere","wall","figure8","spiral"],options.Scenarios));
    all_ctrls = all(ismember(["PID","MPC","NMPC","DOBNMPC"],options.Controllers));
    if all_scenes && all_ctrls
        make_planner_figures();
        make_tracking_figures(summary_csv);
    else
        warning('Skipping tracking figure generation because a subset of scenarios or controllers was selected.');
    end
end
end
