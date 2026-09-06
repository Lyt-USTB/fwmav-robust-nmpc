function output = make_retained_solution(warm,controller,failed,step,reason)
%MAKE_RETAINED_SOLUTION Advance the last successful horizon by one interval.
assert(can_retain_last_solution(warm,controller), ...
    'A held output requires a finite previous NMPC horizon.');
if nargin<3 || ~isstruct(failed), failed=struct; end
if nargin<4, step=NaN; end
if nargin<5, reason="unacceptable solver result"; end
output=failed;
shifted_X=[warm.X(:,2:end),warm.X(:,end)];
shifted_U=[warm.U(:,2:end),warm.U(:,end)];
output.X=shifted_X;
output.U=shifted_U;
if isfield(warm,'Z'), output.Z=warm.Z; else, output.Z=zeros(controller.nx,0); end
output.u_raw=shifted_U(:,1);
output.u_applied=min(controller.cfg.input.upper, ...
    max(controller.cfg.input.lower,output.u_raw));
output.decision=[shifted_X(:);output.Z(:);shifted_U(:)];
output.return_status="held";
output.accepted_status=false;
output.converged=false;
output.solver_used="held";
if ~isfield(output,'solver_fallback'), output.solver_fallback=false; end
if ~isfield(output,'solver_fallback_reason'), output.solver_fallback_reason=""; end
output.held=true;
output.held_step=step;
output.held_reason=string(reason);
if isfield(failed,'return_status')
    output.held_failure_status=string(failed.return_status);
else
    output.held_failure_status="exception";
end
if ~isfield(output,'max_equality_error'), output.max_equality_error=NaN; end
if ~isfield(output,'raw_constraint_value'), output.raw_constraint_value=[]; end
if ~isfield(output,'constraint_value'), output.constraint_value=[]; end
if ~isfield(output,'solver_inf_pr'), output.solver_inf_pr=NaN; end
if ~isfield(output,'solver_inf_du'), output.solver_inf_du=NaN; end
if ~isfield(output,'solver_stats') || ~isstruct(output.solver_stats)
    output.solver_stats=struct;
end
output.solver_stats.return_status="held";
if ~isfield(output,'qp_status'), output.qp_status=strings(0,1); end
if ~isfield(output,'qp_records'), output.qp_records=table; end
if ~isfield(output,'qp_count'), output.qp_count=numel(output.qp_status); end
if ~isfield(output,'qp_expected_count'), output.qp_expected_count=NaN; end
if ~isfield(output,'qp_all_solved'), output.qp_all_solved=false; end
if ~isfield(output,'qp_nwsr_limit'), output.qp_nwsr_limit=NaN; end
output.warm_start_input_shifted=true;
output.warm_start_shift_error=0;
output.warm_start_duals_used=false;
output.warm_start_duals_shifted=false;
output.initial_guess_source="held_shifted_sequence";
if ~isfield(output,'initial_max_equality_error'), output.initial_max_equality_error=NaN; end
if ~isfield(output,'initial_minimum_input_bound_margin'), output.initial_minimum_input_bound_margin=NaN; end
if ~isfield(output,'initial_maximum_trim_input_error'), output.initial_maximum_trim_input_error=NaN; end
if ~isfield(output,'initial_max_rate_constraint_violation'), output.initial_max_rate_constraint_violation=NaN; end
if ~isfield(output,'initial_max_input_box_violation'), output.initial_max_input_box_violation=NaN; end
if ~isfield(output,'initial_max_dynamic_equality_violation'), output.initial_max_dynamic_equality_violation=NaN; end
if ~isfield(output,'initial_guess_forward_roll_enabled'), output.initial_guess_forward_roll_enabled=true; end
% Do not carry stale duals from a failed solve into the next held horizon.
output.lam_x=[];
output.lam_g=[];
end
