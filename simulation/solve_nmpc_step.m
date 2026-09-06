function output = solve_nmpc_step(controller,x,X_reference,u_previous,w_hat, ...
    warm,step_index,return_on_qp_failure,initialization)
%SOLVE_NMPC_STEP Solve one constrained NMPC control interval.

if nargin<6
    warm = struct;
end
if nargin<7
    step_index = NaN;
end
if nargin<8
    return_on_qp_failure = false;
end
if nargin<9 || isempty(initialization)
    initialization = struct;
end
if ~isfield(initialization,'forward_roll_enabled')
    initialization.forward_roll_enabled = true;
end
initialization.u_previous = u_previous;
if ~isfield(initialization,'use_previous_optimal')
    initialization.use_previous_optimal = isfield(warm,'X') && ...
        isfield(warm,'U');
end
nx = controller.nx;
nu = controller.nu;
Np = controller.Np;
nZ = 0;
if isfield(controller,'nZ')
    nZ = controller.nZ;
end
assert(isequal(size(X_reference),[nx,Np+1]));
% Rotate the psi=0 terminal weight into the current measured yaw frame.
% The P block is a parameter only: the NLP variables, stage cost,
% constraints, DARE and solver settings are the same either way.
if isfield(controller,'terminal_weight_parameterized') && ...
        logical(controller.terminal_weight_parameterized)
    psi_current = double(x(9));
    P_psi = rotate_terminal_weight_for_yaw(controller.P,psi_current);
else
    P_psi = controller.P;
end
parameter = [x(:);X_reference(:);u_previous(:);w_hat(:);P_psi(:)];
guess = make_nmpc_initial_guess( ...
    controller,x,X_reference,w_hat,warm,initialization);
initial = guess.decision;
initial_constraint_value = full(controller.constraint_function( ...
    initial,parameter));
initial_guess_objective = NaN;
if isfield(controller,'objective_function')
    initial_guess_objective = full(controller.objective_function(initial,parameter));
end
initial_violation = initial_guess_constraint_violations( ...
    controller,guess,u_previous,parameter);
if initialization.forward_roll_enabled && ...
        (initial_violation.rate_max>1e-9 || ...
         initial_violation.box_max>1e-9 || ...
         initial_violation.inner_budget_max>1e-9)
    error('solve_nmpc_step:initialGuessInfeasible', ...
        ['Initial guess violates input constraints at step %d: ' ...
         'rate=%.16g, box=%.16g, inner-budget=%.16g.'],step_index, ...
         initial_violation.rate_max,initial_violation.box_max, ...
         initial_violation.inner_budget_max);
end
solver_arguments = {'x0',initial,'p',parameter, ...
    'lbx',controller.lbx,'ubx',controller.ubx, ...
    'lbg',controller.lbg,'ubg',controller.ubg};
% A primal warm start is a true IPOPT warm start only when the previous
% primal-dual pair is supplied with it.  A cold start omits these fields,
% and IPOPT then uses its fixed mu_init.  Shifting the pair together is the
% constraint analogue of the explicit X/U receding-horizon shift, and still
% hands the previous lam_x and lam_g to IPOPT.
warm_for_solver = warm;
dual_shifted = false;
dual_shift_attempted = false;
dual_shift_ok = false;
is_ipopt = ~isfield(controller,'solver_type') || ...
    ~strcmpi(string(controller.solver_type),'sqpmethod');
if is_ipopt && isfield(warm,'X') && isfield(warm,'U') ...
        && isfield(warm,'lam_x') && isfield(warm,'lam_g')
    [shifted_lam_x,shifted_lam_g,dual_shift_ok] = ...
        shift_nmpc_warm_duals(warm,controller);
    dual_shift_attempted = true;
    if dual_shift_ok
        warm_for_solver.lam_x = shifted_lam_x;
        warm_for_solver.lam_g = shifted_lam_g;
        dual_shifted = true;
    else
        warm_for_solver = rmfield(warm_for_solver,{'lam_x','lam_g'});
    end
end
warm_start_duals_used = false;
if is_ipopt && isfield(warm_for_solver,'lam_x') && isfield(warm_for_solver,'lam_g') ...
        && numel(warm_for_solver.lam_x)==numel(initial) ...
        && numel(warm_for_solver.lam_g)==numel(controller.lbg) ...
        && all(isfinite(warm_for_solver.lam_x(:))) ...
        && all(isfinite(warm_for_solver.lam_g(:)))
    solver_arguments = [solver_arguments, ...
        {'lam_x0',warm_for_solver.lam_x(:), ...
        'lam_g0',warm_for_solver.lam_g(:)}]; %#ok<AGROW>
    warm_start_duals_used = true;
end
[solution,stats,sqp_trace,qp_status,qp_records,qp_log_path,solver_exception] = ...
    call_sqp_solver(controller,solver_arguments,step_index);
qp_failed = any(qp_status=="QP FAILED");
if ~qp_failed && strlength(solver_exception)>0 && ...
        contains(lower(solver_exception),"working set")
    qp_failed = true;
end
if (qp_failed || strlength(solver_exception)>0) && return_on_qp_failure
    % The caller reads this record and then constructs a fresh SQP and QP
    % object.  No failed primal iterate reaches the plant or the next
    % receding-horizon warm start.
    output = struct;
    output.u_raw = nan(nu,1);
    output.u_applied = nan(nu,1);
    output.X = [];
    output.Z = [];
    output.U = [];
    output.S = [];
    output.max_slack = NaN;
    output.decision = [];
    output.parameter = parameter;
    output.constraint_value = [];
    output.raw_constraint_value = [];
    output.cost = NaN;
    output.solver_stats = stats;
    output.sqp_iteration_trace = sqp_trace;
    output.qp_status = qp_status;
    output.qp_records = qp_records;
    output.qp_log_path = qp_log_path;
    output.qp_solver = string(controller.qp_solver);
    output.qp_count = numel(qp_status);
    if isfield(stats,'n_call_QP')
        output.qp_expected_count = double(stats.n_call_QP);
    elseif isfield(stats,'iter_count')
        output.qp_expected_count = double(stats.iter_count);
    else
        output.qp_expected_count = NaN;
    end
    output.qp_all_solved = false;
    output.qp_failure = qp_failed || strlength(solver_exception)>0;
    output.qp_failure_qp = find(qp_status=="QP FAILED",1,'first');
    output.qp_exception = solver_exception;
    output.exception_text = string(solver_exception);
    if isfield(controller,'qp_nWSR')
        output.qp_nWSR_limit = controller.qp_nWSR;
    else
        output.qp_nWSR_limit = NaN;
    end
    output.converged = false;
    if qp_failed
        output.return_status = "QP_FAILED";
    else
        output.return_status = "SQP_EXCEPTION";
    end
    output.accepted_status = false;
    if strlength(solver_exception)>0
        % A qrqp failure may leave only the plugin's inner working-set
        % table in the diary.  Those columns are not the SQP NLP residuals
        % and must not be recorded as inf_pr or inf_du.
        output.solver_inf_pr = NaN;
        output.solver_inf_du = NaN;
    elseif isempty(sqp_trace)
        output.solver_inf_pr = NaN;
        output.solver_inf_du = NaN;
    else
        output.solver_inf_pr = sqp_trace.inf_pr(end);
        output.solver_inf_du = sqp_trace.inf_du(end);
    end
    output.warm_start_used = isfield(warm,'X') && isfield(warm,'U');
    output.warm_start_duals_used = warm_start_duals_used;
    output.warm_start_duals_shifted = dual_shifted;
    output.warm_start_dual_shift_attempted_count = double(dual_shift_attempted);
    output.warm_start_dual_shift_ok_count = double(dual_shift_attempted && dual_shift_ok);
    output.warm_start_dual_shift_failed_count = double(dual_shift_attempted && ~dual_shift_ok);
    output.warm_start_input_shifted = logical(guess.input_shifted);
    output.warm_start_shift_error = guess.shifted_input_error;
    output.initial_guess_source = guess.source;
    output.initial_max_equality_error = max_dynamic_equality_error( ...
        initial_constraint_value,controller);
    output.initial_minimum_input_bound_margin = ...
        guess.minimum_input_bound_margin;
    output.initial_maximum_trim_input_error = ...
        guess.maximum_trim_input_error;
    output.initial_max_rate_constraint_violation = initial_violation.rate_max;
    output.initial_max_input_box_violation = initial_violation.box_max;
    output.initial_max_inner_budget_violation = initial_violation.inner_budget_max;
    output.initial_max_dynamic_equality_violation = initial_violation.dynamic_max;
    output.initial_guess_forward_roll_enabled = logical(initialization.forward_roll_enabled);
    output.initial_guess_objective = initial_guess_objective;
    return
end
if qp_failed
    error('solve_nmpc_step:qpFailure', ...
        'SQP QP subproblem was not solved at control step %d.', ...
        step_index);
end
if strlength(solver_exception)>0
    error('solve_nmpc_step:solverFailure','%s',solver_exception);
end
if isempty(fieldnames(stats))
    error('solve_nmpc_step:solverFailure', ...
        'Solver returned no statistics.');
end
decision = full(solution.x);
X = reshape(decision(1:controller.nX),nx,Np+1);
if nZ>0
    Z = reshape(decision(controller.nX+(1:nZ)),nx,nZ/nx);
else
    Z = zeros(nx,0);
end
U = reshape(decision(controller.nX+nZ+(1:controller.nU)),nu,Np);
if isfield(controller,'nS') && controller.nS>0
    S = reshape(decision(controller.nX+nZ+controller.nU+(1:controller.nS)),nu,Np);
else
    S = zeros(nu,0);
end
u_raw = U(:,1);
u_applied = min(controller.cfg.input.upper, ...
    max(controller.cfg.input.lower,u_raw));
constraint_value = full(solution.g);
output.u_raw = u_raw;
output.u_applied = u_applied;
output.X = X;
output.Z = Z;
output.U = U;
output.S = S;
if isempty(S)
    output.max_slack = 0;
else
    output.max_slack = max(S,[],'all');
end
% Keep the raw NLP objects available for inspecting a failure point.
% These are read-only copies of the solver result and change neither the
% solve nor its stopping criteria.
output.decision = decision;
output.parameter = parameter;
output.constraint_value = constraint_value;
if isfield(controller,'raw_constraint_function')
    output.raw_constraint_value = full(controller.raw_constraint_function( ...
        decision,parameter));
else
    output.raw_constraint_value = constraint_value;
end
output.cost = full(solution.f);
output.solver_stats = stats;
output.sqp_iteration_trace = sqp_trace;
output.qp_status = qp_status;
output.qp_records = qp_records;
output.qp_log_path = qp_log_path;
output.exception_text = string(solver_exception);
output.qp_solver = string(controller.qp_solver);
output.qp_count = numel(qp_status);
if isfield(stats,'n_call_QP')
    output.qp_expected_count = double(stats.n_call_QP);
elseif isfield(stats,'iter_count')
    output.qp_expected_count = double(stats.iter_count);
else
    output.qp_expected_count = NaN;
end
output.qp_all_solved = ~isempty(qp_status) && ...
    all(qp_status=="QP SOLVED") && ...
    (~isfinite(output.qp_expected_count) || ...
     output.qp_count==output.qp_expected_count);
output.qp_failure = isfield(controller,'solver_type') && ...
    strcmpi(string(controller.solver_type),'sqpmethod') && ...
    ~output.qp_all_solved;
if isfield(controller,'qp_nWSR')
    output.qp_nWSR_limit = controller.qp_nWSR;
else
    output.qp_nWSR_limit = NaN;
end
output.converged = logical(stats.success);
if isfield(stats,'return_status')
    output.return_status = string(stats.return_status);
else
    output.return_status = "";
end
output.accepted_status = nmpc_status_accepted(output.return_status);
% sqpmethod does not expose IPOPT's iterations.inf_pr/inf_du struct, so use
% its native iteration trace when available.  The acceptance threshold then
% stays tied to the solver's own final residuals.
if ~isempty(sqp_trace)
    output.solver_inf_pr = sqp_trace.inf_pr(end);
    output.solver_inf_du = sqp_trace.inf_du(end);
elseif isfield(stats,'iterations') && ...
        isfield(stats.iterations,'inf_pr') && ...
        ~isempty(stats.iterations.inf_pr)
    % IPOPT exposes the primal/dual residual trajectories through
    % stats.iterations; use the final values for the same per-step report
    % used by the SQP path rather than replacing them with a post-hoc
    % constraint norm and NaN dual residual.
    output.solver_inf_pr = double(full(stats.iterations.inf_pr(end)));
    if isfield(stats.iterations,'inf_du') && ...
            ~isempty(stats.iterations.inf_du)
        output.solver_inf_du = double(full(stats.iterations.inf_du(end)));
    else
        output.solver_inf_du = NaN;
    end
else
    output.solver_inf_pr = max(abs(constraint_value));
    output.solver_inf_du = NaN;
end
output.warm_start_used = isfield(warm,'X') && isfield(warm,'U');
output.warm_start_duals_used = warm_start_duals_used;
output.warm_start_duals_shifted = dual_shifted;
output.warm_start_dual_shift_attempted_count = double(dual_shift_attempted);
output.warm_start_dual_shift_ok_count = double(dual_shift_attempted && dual_shift_ok);
output.warm_start_dual_shift_failed_count = double(dual_shift_attempted && ~dual_shift_ok);
output.warm_start_input_shifted = logical(guess.input_shifted);
output.warm_start_shift_error = guess.shifted_input_error;
% Preserve the final primal-dual pair for the next shifted horizon.
if isfield(solution,'lam_x')
    output.lam_x = full(solution.lam_x);
else
    output.lam_x = [];
end
if isfield(solution,'lam_g')
    output.lam_g = full(solution.lam_g);
else
    output.lam_g = [];
end
output.mu_final = NaN;
if isfield(stats,'iterations') && isfield(stats.iterations,'mu') ...
        && ~isempty(stats.iterations.mu)
    mu_values = full(stats.iterations.mu);
    output.mu_final = mu_values(end);
end
output.max_equality_error = max_dynamic_equality_error( ...
    constraint_value,controller);
output.max_raw_equality_error = max_dynamic_equality_error( ...
    output.raw_constraint_value,controller);
output.initial_guess_source = guess.source;
output.initial_max_equality_error = max_dynamic_equality_error( ...
    initial_constraint_value,controller);
output.initial_minimum_input_bound_margin = ...
    guess.minimum_input_bound_margin;
output.initial_maximum_trim_input_error = ...
    guess.maximum_trim_input_error;
output.initial_max_rate_constraint_violation = initial_violation.rate_max;
output.initial_max_input_box_violation = initial_violation.box_max;
output.initial_max_inner_budget_violation = initial_violation.inner_budget_max;
output.initial_max_dynamic_equality_violation = initial_violation.dynamic_max;
output.initial_guess_forward_roll_enabled = logical(initialization.forward_roll_enabled);
output.initial_guess_objective = initial_guess_objective;
end

function value = max_dynamic_equality_error(values,controller)
% Keep mixed rate inequalities out of the reported dynamics residual.
if isfield(controller,'n_dynamic_constraints')
    count = controller.n_dynamic_constraints;
else
    count = numel(values);
end
count = min(count,numel(values));
if count==0
    value = 0;
else
    value = max(abs(values(1:count)));
end
end

function violation = initial_guess_constraint_violations( ...
    controller,guess,u_previous,parameter)
%INITIAL_GUESS_CONSTRAINT_VIOLATIONS Pre-solve check of the initial guess.
raw = full(controller.raw_constraint_function(guess.decision,parameter));
n_dynamic = min(controller.n_dynamic_constraints,numel(raw));
if n_dynamic>0
    dynamic_max = max(abs(raw(1:n_dynamic)));
else
    dynamic_max = 0;
end
if isfield(controller,'n_rate_constraints') && controller.n_rate_constraints>0
    nrate=controller.n_rate_constraints;
    rate_values = raw(n_dynamic+(1:nrate));
    low = double(controller.lbg(n_dynamic+(1:nrate)));
    high = double(controller.ubg(n_dynamic+(1:nrate)));
    rate_max = max([max(low-rate_values,[],'all'), ...
        max(rate_values-high,[],'all'),0]);
else
    rate_max = 0;
end
U = double(guess.U);
lo = double(controller.cfg.input.lower(:));
hi = double(controller.cfg.input.upper(:));
box_max = max([max(lo-U,[],'all'),max(U-hi,[],'all'),0]);
% Explicitly recompute the rate group from the parameter-side previous
% command as a second, unscaled check.  This also catches any malformed raw
% constraint metadata before the solver is called.
if isfield(controller,'rate_constraints_enabled') && ...
        logical(controller.rate_constraints_enabled)
    du = U-[double(u_previous(:)),U(:,1:end-1)];
    du_max = double(controller.input_rate_du_max(:));
    rate_direct = max([max(-du_max-du,[],'all'), ...
        max(du-du_max,[],'all'),0]);
    rate_max = max(rate_max,rate_direct);
end
violation = struct('dynamic_max',dynamic_max,'rate_max',rate_max, ...
    'box_max',box_max,'inner_budget_max',0);
if isfield(controller,'n_inner_budget_constraints') && ...
        controller.n_inner_budget_constraints>0
    nrate=controller.n_rate_constraints;
    ninner=controller.n_inner_budget_constraints;
    inner_values=raw(n_dynamic+nrate+(1:ninner));
    inner_lo=double(controller.lbg(n_dynamic+nrate+(1:ninner)));
    inner_hi=double(controller.ubg(n_dynamic+nrate+(1:ninner)));
    violation.inner_budget_max=max([max(inner_lo-inner_values,[],'all'), ...
        max(inner_values-inner_hi,[],'all'),0]);
end
end
