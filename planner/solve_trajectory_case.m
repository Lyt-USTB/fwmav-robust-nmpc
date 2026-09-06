function result = solve_trajectory_case(cfg)
%SOLVE_TRAJECTORY_CASE Solve one planner case with CasADi and IPOPT.

import casadi.*

model = build_casadi_planner_nlp(cfg);
if isfield(cfg,'initial_decision')
    z0 = cfg.initial_decision(:);
else
    z0 = initial_planner_decision(cfg);
end
if numel(z0) ~= model.n_variables
    error('Initial decision length does not match the NLP variable count.');
end

options = struct;
options.print_time = true;
options.ipopt = struct;
options.ipopt.print_level = 3;
options.ipopt.max_iter = 3000;
options.ipopt.tol = 1e-9;
options.ipopt.constr_viol_tol = 1e-9;
options.ipopt.acceptable_tol = 1e-8;
options.ipopt.acceptable_constr_viol_tol = 1e-8;
options.ipopt.mu_strategy = 'adaptive';
options.ipopt.linear_solver = 'mumps';
options.ipopt.nlp_scaling_method = 'gradient-based';

solver_name = ['planner_' char(cfg.name) '_' char(cfg.formulation)];
solver = nlpsol(solver_name,'ipopt',model.nlp,options);
solution = solver('x0',z0,'lbx',model.lbx,'ubx',model.ubx, ...
    'lbg',model.lbg,'ubg',model.ubg);
stats = solver.stats();

z = full(solution.x);
g_value = full(solution.g);
[C,A,T] = unpack_planner_decision(z,cfg);

result.cfg = cfg;
result.decision = z;
result.coefficients = C;
result.heading_coefficients = A;
result.durations = T;
result.cost = full(solution.f);
result.exitflag = double(stats.success);
result.solver_stats = stats;
result.solver_name = 'CasADi 3.5.5 + IPOPT';
result.sampled_max_inequality = max([g_value(~model.constraint_is_equality);0]);
result.sampled_max_equality = ...
    max(abs([g_value(model.constraint_is_equality);0]));
result.trajectory = evaluate_planner_trajectory( ...
    C,A,T,cfg,cfg.dense_time_step);
result.verification = verify_planner_result(result);
end
