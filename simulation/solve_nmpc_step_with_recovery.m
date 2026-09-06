function [output,meta] = solve_nmpc_step_with_recovery( ...
    controller,ipopt_controller,x,X_reference,u_previous,w_hat,warm,step_index,initialization)
%SOLVE_NMPC_STEP_WITH_RECOVERY SQP, then cold SQP, then IPOPT.
%
% The primary solver is SQP with the configured QP plugin.  If a QP
% subproblem fails, the SQP run does not converge, or the SQP call raises
% an exception, the same NLP is solved once more from a cold SQP start
% generated at the trim target.  Only when that cold attempt is not
% accepted does the chain fall back to IPOPT.  No candidate selection
% takes place.

if nargin<8
    step_index = NaN;
end
if nargin<9 || isempty(initialization)
    initialization = struct('forward_roll_enabled',true, ...
        'use_previous_optimal',isfield(warm,'X') && isfield(warm,'U'));
end

meta = struct('step',step_index,'solver_fallback',false, ...
    'fallback_reason',"",'sqp_exception',"",'sqp_status',"", ...
    'sqp_iterations',NaN,'sqp_inf_pr',NaN,'sqp_inf_du',NaN, ...
    'sqp_objective',NaN,'sqp_qp_status',strings(0,1), ...
    'sqp_qp_records',table,'ipopt_status',"",'ipopt_iterations',NaN, ...
    'ipopt_inf_pr',NaN,'ipopt_inf_du',NaN,'ipopt_objective',NaN, ...
    'sqp_cold_used',false,'sqp_cold_accepted',false, ...
    'sqp_cold_status',"",'sqp_cold_iterations',NaN, ...
    'sqp_cold_inf_pr',NaN,'sqp_cold_inf_du',NaN, ...
    'sqp_cold_objective',NaN, ...
    'sqp_cold_qp_status',strings(0,1),'sqp_cold_qp_records',table, ...
    'sqp_cold_exception',"", ...
    'sqp_gate_metrics',nan(6,1),'sqp_gate_accepted',false, ...
    'ipopt_gate_metrics',nan(6,1),'ipopt_gate_accepted',false, ...
    'physical_gate_source',"",'physical_gate_accepted',false);

physical_gate = isfield(initialization,'physical_gate_enabled') && ...
    logical(initialization.physical_gate_enabled);
active_set_active = isfield(initialization,'active_set_logging') && ...
    logical(initialization.active_set_logging);

first = [];
try
    % return_on_qp_failure keeps a failed SQP primal iterate out of the
    % plant and returns the QP ledger to the caller.
    first = solve_nmpc_step(controller,x,X_reference,u_previous,w_hat, ...
        warm,step_index,true,initialization);
catch exception
    meta.sqp_exception = string(exception.message);
end

if ~isempty(first)
    % solve_nmpc_step returns the QP plugin exception when the QP option
    % error_on_fail=false lets sqpmethod return normally.
    if isfield(first,'exception_text') && ...
            strlength(string(first.exception_text))>0
        meta.sqp_exception = string(first.exception_text);
    elseif isfield(first,'qp_exception') && ...
            strlength(string(first.qp_exception))>0
        meta.sqp_exception = string(first.qp_exception);
    end
    meta.sqp_status = string(first.return_status);
    meta.sqp_iterations = nmpc_iteration_count_local(first);
    [meta.sqp_inf_pr,meta.sqp_inf_du] = nmpc_final_infeasibility_local(first);
    if isfield(first,'cost') && isfinite(double(first.cost))
        meta.sqp_objective = double(first.cost);
    end
    if isfield(first,'qp_status')
        meta.sqp_qp_status = string(first.qp_status(:));
    end
    if isfield(first,'qp_records')
        meta.sqp_qp_records = first.qp_records;
    end
end


% The returned SQP point is judged by the raw physical gate before the
% solver status and statistics are used to request an IPOPT recovery.  A
% point that satisfies all six physical blocks is accepted and applied
% even when the SQP status string is not a success.
if physical_gate && ~isempty(first) && meta.sqp_gate_accepted
    output = first;
    output.solver_used = "sqp-qrqp";
    output.solver_fallback = false;
    output.solver_fallback_reason = "";
    output.sqp_attempt = first;
    output.physical_gate_source = "sqp";
    output.physical_gate_accepted = true;
    output.sqp_gate_metrics = meta.sqp_gate_metrics;
    output.sqp_gate_accepted = true;
    output.ipopt_gate_metrics = nan(6,1);
    output.ipopt_gate_accepted = false;
    output.warm_start_dual_shift_attempted_count = get_dual_count(first,'warm_start_dual_shift_attempted_count');
    output.warm_start_dual_shift_ok_count = get_dual_count(first,'warm_start_dual_shift_ok_count');
    output.warm_start_dual_shift_failed_count = get_dual_count(first,'warm_start_dual_shift_failed_count');
    % Downstream bookkeeping uses accepted_status to decide whether the
    % returned point may be applied; preserve return_status for reporting.
    output.accepted_status = true;
    output.converged = true;
    meta.physical_gate_source = "sqp";
    meta.physical_gate_accepted = true;
    return
end

sqp_qp_failed = ~isempty(first) && isfield(first,'qp_failure') && ...
    logical(first.qp_failure);
sqp_not_converged = isempty(first) || ...
    ~nmpc_status_accepted_local(first.return_status) || ...
    ~isfield(first,'converged') || ~logical(first.converged);
sqp_exception = strlength(meta.sqp_exception)>0;
need_fallback = sqp_qp_failed || sqp_not_converged || sqp_exception;

if ~need_fallback
    output = first;
    output.solver_used = "sqp-qrqp";
    output.solver_fallback = false;
    output.solver_fallback_reason = "";
    output.sqp_attempt = first;
    return
end

% Once a shifted warm horizon is available, the policy is one warm SQP
% attempt only: a failed warm attempt is returned to the caller, which
% applies the shifted-horizon retained policy, rather than launching cold
% SQP or IPOPT.  Only a genuinely unavailable warm horizon, the trim and
% cold initial-guess path, runs the full cascade.
% `previous_optimal_available` is not consulted here: a retained step still
% supplies a shifted primal horizon for the next step even though it is not
% an accepted optimum, and such a horizon counts as warm.
warm_sqp_only_warm_only = logical(get_field_or_default(initialization, ...
    'warm_sqp_only',false));
warm_horizon_available = isfield(warm,'X') && ...
    isfield(warm,'U') && ~isempty(warm.X) && ~isempty(warm.U);
if warm_sqp_only_warm_only && warm_horizon_available
    reasons = strings(0,1);
    if sqp_qp_failed, reasons(end+1) = "QP_FAILED"; end %#ok<AGROW>
    if sqp_not_converged, reasons(end+1) = "SQP_NOT_CONVERGED"; end %#ok<AGROW>
    if sqp_exception, reasons(end+1) = "SQP_EXCEPTION"; end %#ok<AGROW>
    meta.solver_fallback = false;
    meta.fallback_reason = strjoin(reasons,"+");
    output = warm_only_failure_output(first,meta);
    return
end

reasons = strings(0,1);
if sqp_qp_failed, reasons(end+1) = "QP_FAILED"; end %#ok<AGROW>
if sqp_not_converged, reasons(end+1) = "SQP_NOT_CONVERGED"; end %#ok<AGROW>
if sqp_exception, reasons(end+1) = "SQP_EXCEPTION"; end %#ok<AGROW>
meta.solver_fallback = true;
meta.fallback_reason = strjoin(reasons,"+");

% Retry the same NLP once from the cold forward-roll path.  Passing
% use_previous_optimal=false is what distinguishes this from the first
% call; the warm struct is kept only as an inert container for the shared
% interface.
cold_initialization = initialization;
cold_initialization.use_previous_optimal = false;
try
    cold_solver = controller;
    cold = solve_nmpc_step(cold_solver,x,X_reference,u_previous,w_hat, ...
        warm,step_index,true,cold_initialization);
    meta.sqp_cold_used = true;
    meta.sqp_cold_status = string(get_field_or_default(cold,'return_status',""));
    meta.sqp_cold_iterations = nmpc_iteration_count_local(cold);
    [meta.sqp_cold_inf_pr,meta.sqp_cold_inf_du] = ...
        nmpc_final_infeasibility_local(cold);
    if isfield(cold,'cost') && isfinite(double(cold.cost))
        meta.sqp_cold_objective = double(cold.cost);
    end
    if isfield(cold,'qp_status')
        meta.sqp_cold_qp_status = string(cold.qp_status(:));
    end
    if isfield(cold,'qp_records')
        meta.sqp_cold_qp_records = cold.qp_records;
    end
    cold_success = isfield(cold,'solver_stats') && ...
        isfield(cold.solver_stats,'success') && ...
        logical(cold.solver_stats.success) && ...
        nmpc_status_accepted_local(meta.sqp_cold_status);
catch exception
    cold = [];
    meta.sqp_cold_used = true;
    meta.sqp_cold_exception = string(exception.message);
    cold_success = false;
end


if cold_success
    meta.sqp_cold_accepted = true;
    output = cold;
    output.solver_used = "sqp-cold";
    output.solver_fallback = true;
    output.solver_fallback_reason = meta.fallback_reason+"+SQP_COLD_ACCEPTED";
    output.sqp_attempt = first;
    output.sqp_cold_attempt = cold;
    output.sqp_cold_used = true;
    output.sqp_cold_accepted = true;
    output.sqp_cold_status = meta.sqp_cold_status;
    output.sqp_cold_iterations = meta.sqp_cold_iterations;
    output.sqp_cold_inf_pr = meta.sqp_cold_inf_pr;
    output.sqp_cold_inf_du = meta.sqp_cold_inf_du;
    output.sqp_cold_objective = meta.sqp_cold_objective;
    output.sqp_cold_qp_status = meta.sqp_cold_qp_status;
    output.sqp_cold_qp_records = meta.sqp_cold_qp_records;
    output.sqp_cold_exception = meta.sqp_cold_exception;
    output.sqp_attempt_status = meta.sqp_status;
    output.sqp_attempt_iterations = meta.sqp_iterations;
    output.sqp_attempt_inf_pr = meta.sqp_inf_pr;
    output.sqp_attempt_inf_du = meta.sqp_inf_du;
    output.sqp_attempt_objective = meta.sqp_objective;
    output.sqp_attempt_qp_status = meta.sqp_qp_status;
    output.sqp_attempt_qp_records = meta.sqp_qp_records;
    output.sqp_attempt_exception = meta.sqp_exception;
    output.warm_start_dual_shift_attempted_count = ...
        get_dual_count(first,'warm_start_dual_shift_attempted_count') + ...
        get_dual_count(cold,'warm_start_dual_shift_attempted_count');
    output.warm_start_dual_shift_ok_count = ...
        get_dual_count(first,'warm_start_dual_shift_ok_count') + ...
        get_dual_count(cold,'warm_start_dual_shift_ok_count');
    output.warm_start_dual_shift_failed_count = ...
        get_dual_count(first,'warm_start_dual_shift_failed_count') + ...
        get_dual_count(cold,'warm_start_dual_shift_failed_count');
    return
end

% The cold SQP result was not accepted; continue with the existing IPOPT
% fallback.  The original initialization is deliberately preserved here so
% this new tier changes only the explicitly requested cold SQP retry.
meta.fallback_reason = meta.fallback_reason+"+SQP_COLD_FAILED";
try
    fallback = solve_nmpc_step(ipopt_controller,x,X_reference, ...
        u_previous,w_hat,warm,step_index,false,initialization);
catch exception
    % Keep both solver attempts, for the retained policy and for the
    % active-set records.  The runner rejects this record
    % (accepted_status=false) and applies the shifted horizon.
    output = diagnostic_ipopt_exception_output(first,meta,exception);
    return
end


fallback_inf_pr = NaN;
fallback_inf_du = NaN;
if isfield(fallback,'solver_inf_pr'), fallback_inf_pr = double(fallback.solver_inf_pr); end
if isfield(fallback,'solver_inf_du'), fallback_inf_du = double(fallback.solver_inf_du); end
if ~physical_gate && (~nmpc_status_accepted_local(fallback.return_status) || ...
        ~isfinite(fallback_inf_pr) || fallback_inf_pr>=1e-6)
    meta.ipopt_status = string(fallback.return_status);
    meta.ipopt_iterations = nmpc_iteration_count_local(fallback);
    [meta.ipopt_inf_pr,meta.ipopt_inf_du] = ...
        nmpc_final_infeasibility_local(fallback);
    output = fallback;
    output.solver_used = "ipopt-fallback";
    output.solver_fallback = true;
    output.solver_fallback_reason = meta.fallback_reason;
    output.sqp_attempt = first;
    output.sqp_attempt_status = meta.sqp_status;
    output.sqp_attempt_iterations = meta.sqp_iterations;
    output.sqp_attempt_inf_pr = meta.sqp_inf_pr;
    output.sqp_attempt_inf_du = meta.sqp_inf_du;
    output.sqp_attempt_objective = meta.sqp_objective;
    output.sqp_attempt_qp_status = meta.sqp_qp_status;
    output.sqp_attempt_qp_records = meta.sqp_qp_records;
    output.sqp_attempt_exception = meta.sqp_exception;
    output.sqp_cold_used = meta.sqp_cold_used;
    output.sqp_cold_accepted = meta.sqp_cold_accepted;
    output.sqp_cold_status = meta.sqp_cold_status;
    output.sqp_cold_iterations = meta.sqp_cold_iterations;
    output.sqp_cold_inf_pr = meta.sqp_cold_inf_pr;
    output.sqp_cold_inf_du = meta.sqp_cold_inf_du;
    output.sqp_cold_objective = meta.sqp_cold_objective;
    output.sqp_cold_qp_status = meta.sqp_cold_qp_status;
    output.sqp_cold_qp_records = meta.sqp_cold_qp_records;
    output.sqp_cold_exception = meta.sqp_cold_exception;
    output.exception_text = meta.sqp_exception;
    output.accepted_status = false;
    output.converged = false;
    return
end

meta.ipopt_status = string(fallback.return_status);
meta.ipopt_iterations = nmpc_iteration_count_local(fallback);
[meta.ipopt_inf_pr,meta.ipopt_inf_du] = ...
    nmpc_final_infeasibility_local(fallback);
if isfield(fallback,'cost') && isfinite(double(fallback.cost))
    meta.ipopt_objective = double(fallback.cost);
end


output = fallback;
output.solver_used = "ipopt-fallback";
output.solver_fallback = true;
output.solver_fallback_reason = meta.fallback_reason;
output.sqp_attempt = first;
output.sqp_attempt_status = meta.sqp_status;
output.sqp_attempt_iterations = meta.sqp_iterations;
output.sqp_attempt_inf_pr = meta.sqp_inf_pr;
output.sqp_attempt_inf_du = meta.sqp_inf_du;
output.sqp_attempt_objective = meta.sqp_objective;
output.sqp_attempt_qp_status = meta.sqp_qp_status;
output.sqp_attempt_qp_records = meta.sqp_qp_records;
output.sqp_attempt_exception = meta.sqp_exception;
output.sqp_cold_used = meta.sqp_cold_used;
output.sqp_cold_accepted = meta.sqp_cold_accepted;
output.sqp_cold_status = meta.sqp_cold_status;
output.sqp_cold_iterations = meta.sqp_cold_iterations;
output.sqp_cold_inf_pr = meta.sqp_cold_inf_pr;
output.sqp_cold_inf_du = meta.sqp_cold_inf_du;
output.sqp_cold_objective = meta.sqp_cold_objective;
output.sqp_cold_qp_status = meta.sqp_cold_qp_status;
output.sqp_cold_qp_records = meta.sqp_cold_qp_records;
output.sqp_cold_exception = meta.sqp_cold_exception;
output.exception_text = meta.sqp_exception;
output.sqp_gate_metrics = meta.sqp_gate_metrics;
output.sqp_gate_accepted = meta.sqp_gate_accepted;
% Count both solver calls made by this fallback wrapper.  The SQP attempt
% and the IPOPT fallback each receive the same warm pair, so both calls may
% legitimately enter the dual-shift branch.
output.warm_start_dual_shift_attempted_count = ...
    get_dual_count(first,'warm_start_dual_shift_attempted_count') + ...
    get_dual_count(fallback,'warm_start_dual_shift_attempted_count');
output.warm_start_dual_shift_ok_count = ...
    get_dual_count(first,'warm_start_dual_shift_ok_count') + ...
    get_dual_count(fallback,'warm_start_dual_shift_ok_count');
output.warm_start_dual_shift_failed_count = ...
    get_dual_count(first,'warm_start_dual_shift_failed_count') + ...
    get_dual_count(fallback,'warm_start_dual_shift_failed_count');
output.ipopt_gate_metrics = meta.ipopt_gate_metrics;
output.ipopt_gate_accepted = meta.ipopt_gate_accepted;
if physical_gate
    output.physical_gate_source = "ipopt";
    output.physical_gate_accepted = meta.ipopt_gate_accepted;
    % Do not reject an IPOPT return point on its status or the solver's
    % internal final residual alone: the point is accepted when its raw
    % physical residual blocks pass the gate.  If it fails, leave the
    % command unacceptable so the caller retains the previous solution.
    output.accepted_status = meta.ipopt_gate_accepted;
    output.converged = meta.ipopt_gate_accepted;
    meta.physical_gate_source = "ipopt";
    meta.physical_gate_accepted = meta.ipopt_gate_accepted;
end

function output = warm_only_failure_output(first,meta)
%WARM_SQP_ONLY_WARM_FAILURE_OUTPUT Preserve a failed warm SQP attempt for held.
if isempty(first) || ~isstruct(first)
    output = struct;
else
    output = first;
end
output.solver_used = "sqp-warm-failed";
output.solver_fallback = false;
output.solver_fallback_reason = meta.fallback_reason;
output.sqp_attempt = first;
output.sqp_attempt_status = meta.sqp_status;
output.sqp_attempt_iterations = meta.sqp_iterations;
output.sqp_attempt_inf_pr = meta.sqp_inf_pr;
output.sqp_attempt_inf_du = meta.sqp_inf_du;
output.sqp_attempt_objective = meta.sqp_objective;
output.sqp_attempt_qp_status = meta.sqp_qp_status;
output.sqp_attempt_qp_records = meta.sqp_qp_records;
output.sqp_attempt_exception = meta.sqp_exception;
output.accepted_status = false;
output.converged = false;
if ~isfield(output,'return_status') || strlength(string(output.return_status))==0
    output.return_status = "SQP_WARM_FAILED";
end
if ~isfield(output,'solver_inf_pr'), output.solver_inf_pr = meta.sqp_inf_pr; end
if ~isfield(output,'solver_inf_du'), output.solver_inf_du = meta.sqp_inf_du; end
if ~isfield(output,'qp_status'), output.qp_status = meta.sqp_qp_status; end
if ~isfield(output,'qp_records'), output.qp_records = meta.sqp_qp_records; end
output.sqp_cold_used = false;
output.sqp_cold_accepted = false;
output.ipopt_status = "";
output.ipopt_iterations = NaN;
end

function value = get_field_or_default(s,name,default)
if isstruct(s) && isfield(s,name)
    value = s.(name);
else
    value = default;
end
end
end

function n = get_dual_count(output,name)
n = 0;
if ~isempty(output) && isfield(output,name) && isfinite(double(output.(name)))
    n = double(output.(name));
end
end

function count = nmpc_iteration_count_local(output)
count = NaN;
if isfield(output,'solver_stats') && isfield(output.solver_stats,'iter_count')
    count = double(output.solver_stats.iter_count);
elseif isfield(output,'solver_stats') && ...
        isfield(output.solver_stats,'iterations') && ...
        isfield(output.solver_stats.iterations,'inf_pr')
    count = numel(output.solver_stats.iterations.inf_pr)-1;
end
end

function [inf_pr,inf_du] = nmpc_final_infeasibility_local(output)
inf_pr = NaN; inf_du = NaN;
if isfield(output,'solver_inf_pr'), inf_pr = double(output.solver_inf_pr); end
if isfield(output,'solver_inf_du'), inf_du = double(output.solver_inf_du); end
if ~isfield(output,'solver_stats') || ...
        ~isfield(output.solver_stats,'iterations')
    return
end
it = output.solver_stats.iterations;
if isfield(it,'inf_pr') && ~isempty(it.inf_pr), inf_pr = double(full(it.inf_pr(end))); end
if isfield(it,'inf_du') && ~isempty(it.inf_du), inf_du = double(full(it.inf_du(end))); end
end

function accepted = nmpc_status_accepted_local(status)
status = string(status);
accepted = status=="Solve_Succeeded" | status=="Solved_To_Acceptable_Level";
end

function output = diagnostic_ipopt_exception_output(first,meta,exception)
%DIAGNOSTIC_IPOPT_EXCEPTION_OUTPUT Preserve both solver records.
output = struct;
output.u_raw = nan(4,1); output.u_applied = nan(4,1);
output.X=[]; output.Z=[]; output.U=[]; output.raw_constraint_value=[];
output.constraint_value=[]; output.cost=NaN;
output.return_status="IPOPT_EXCEPTION"; output.accepted_status=false;
output.converged=false; output.solver_used="ipopt-fallback";
output.solver_fallback=true; output.solver_fallback_reason=meta.fallback_reason;
output.sqp_attempt=first; output.sqp_attempt_status=meta.sqp_status;
output.sqp_attempt_iterations=meta.sqp_iterations;
output.sqp_attempt_inf_pr=meta.sqp_inf_pr;
output.sqp_attempt_inf_du=meta.sqp_inf_du;
output.sqp_attempt_objective=meta.sqp_objective;
output.sqp_attempt_qp_status=meta.sqp_qp_status;
output.sqp_attempt_qp_records=meta.sqp_qp_records;
output.sqp_attempt_exception=meta.sqp_exception;
output.sqp_cold_used=meta.sqp_cold_used;
output.sqp_cold_accepted=meta.sqp_cold_accepted;
output.sqp_cold_status=meta.sqp_cold_status;
output.sqp_cold_iterations=meta.sqp_cold_iterations;
output.sqp_cold_inf_pr=meta.sqp_cold_inf_pr;
output.sqp_cold_inf_du=meta.sqp_cold_inf_du;
output.sqp_cold_objective=meta.sqp_cold_objective;
output.sqp_cold_qp_status=meta.sqp_cold_qp_status;
output.sqp_cold_qp_records=meta.sqp_cold_qp_records;
output.sqp_cold_exception=meta.sqp_cold_exception;
output.exception_text=meta.sqp_exception;
output.ipopt_status="EXCEPTION: "+string(exception.message);
output.ipopt_iterations=NaN; output.ipopt_inf_pr=NaN; output.ipopt_inf_du=NaN;
output.qp_status=strings(0,1); output.qp_records=table;
output.qp_count=0; output.qp_expected_count=NaN; output.qp_all_solved=false;
output.qp_failure=false; output.qp_exception=string(exception.message);
output.warm_start_dual_shift_attempted_count=0;
output.warm_start_dual_shift_ok_count=0;
output.warm_start_dual_shift_failed_count=0;
end
