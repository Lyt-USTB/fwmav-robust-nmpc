function controller = build_nmpc_ipopt_controller(base_controller,name_suffix,max_iter, ...
    diagnostic_callback,trace_directory,trace_prefix)
%BUILD_NMPC_IPOPT_CONTROLLER Attach a one-shot IPOPT solver to an existing NLP.
%
% The SQP controller is the primary path; an IPOPT cold solve runs only
% when it fails.  The NLP graph, predictor interpolant, objective,
% constraints and bounds are copied from the already-built SQP controller,
% so this function creates a second solver object and nothing else.  No
% CasADi interpolant is rebuilt inside the receding-horizon loop, and the
% recovery solves exactly the same NLP.

arguments
    base_controller struct
    name_suffix (1,1) string = "nmpc_ipopt"
    max_iter (1,1) double {mustBeInteger,mustBePositive} = 3000
    diagnostic_callback = []
    trace_directory (1,1) string = ""
    trace_prefix (1,1) string = ""
end

import casadi.*
assert(isfield(base_controller,'nlp'), ...
    'The base controller must expose the shared NLP graph.');

options = struct;
options.print_time = false;
options.ipopt.print_level = 0;
options.ipopt.max_iter = max_iter;
% These are the IPOPT settings used for the cross-check;
% the fallback is always cold-started, so no barrier/dual warm start is
% carried over from the SQP attempt.
options.ipopt.tol = 1e-7;
options.ipopt.constr_viol_tol = 1e-8;
options.ipopt.acceptable_tol = 1e-6;
options.ipopt.acceptable_constr_viol_tol = 1e-7;
options.ipopt.mu_strategy = 'adaptive';
options.ipopt.linear_solver = 'mumps';
options.ipopt.warm_start_init_point = 'no';
if ~isempty(diagnostic_callback)
    options.iteration_callback = diagnostic_callback;
end

controller = base_controller;
controller.name = char(name_suffix);
controller.solver_type = 'ipopt';
controller.qp_solver = 'ipopt';
controller.ipopt_max_iter = max_iter;
controller.max_iter = max_iter;
controller.ipopt_options = options;
controller.solver = nlpsol(sprintf('solver_%s',char(name_suffix)), ...
    'ipopt',base_controller.nlp,options);
controller.ipopt_warm_start_enabled = false;
controller.ipopt_warm_start = struct('warm_start_init_point','no');
controller.sqp_warm_start_enabled = false;
controller.qp_nWSR = NaN;
controller.qp_enable_regularisation = false;
controller.qp_hessian_type = "not applicable (IPOPT fallback)";
controller.sqp_log_prefix = char(name_suffix);
if ~isempty(diagnostic_callback)
    controller.nlp_callback = diagnostic_callback;
    controller.nlp_callback_directory = char(trace_directory);
    if strlength(trace_prefix)>0
        controller.nlp_callback_prefix = char(trace_prefix);
    else
        controller.nlp_callback_prefix = char(name_suffix);
    end
elseif isfield(controller,'nlp_callback')
    controller = rmfield(controller,{'nlp_callback','nlp_callback_directory', ...
        'nlp_callback_prefix'});
end
end
