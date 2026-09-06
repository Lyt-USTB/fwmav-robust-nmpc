function options = make_sqp_options(max_iter,qp_config)
%MAKE_SQP_OPTIONS Build the SQP and QP configuration.
%   This helper sets the QP budget, the qpOASES Hessian regularisation, the
%   optional QP solver choice, and whether a retry builds a fresh solver
%   object.  Plant, predictor, objective, constraints and the SQP iteration
%   limit are all outside it.

arguments
    max_iter (1,1) double {mustBeInteger,mustBePositive}
    qp_config struct = struct
end

solver_name = 'qpoases';
if isfield(qp_config,'solver') && strlength(string(qp_config.solver))>0
    solver_name = char(string(qp_config.solver));
end

options = struct;
options.print_time = false;
options.print_header = false;
options.print_iteration = true;
options.max_iter = max_iter;
options.qpsol = solver_name;

% sqpmethod's exact Lagrangian Hessian can be indefinite at the nonconvex
% operating points this NLP reaches.  The exact Hessian is the default; a
% caller may ask for CasADi's limited-memory BFGS approximation instead.
% Only the SQP Hessian construction differs: the NLP expression graph,
% constraints, objective and KKT point are the same.
if isfield(qp_config,'hessian_approximation') && ...
        ~isempty(qp_config.hessian_approximation)
    hessian_approximation = char(string(qp_config.hessian_approximation));
    assert(any(strcmpi(hessian_approximation,{'exact','limited-memory'})), ...
        'hessian_approximation must be exact or limited-memory.');
    options.hessian_approximation = hessian_approximation;
end

% A long run may be launched through a batch MATLAB process.  The per-step
% diary and CSV logging in call_sqp_solver stay, but the launcher can
% suppress CasADi's verbose console table.  This is output only: it changes
% no NLP, QP, tolerance or step.
silent_output = isfield(qp_config,'silent_output') && ...
    logical(qp_config.silent_output);
if silent_output
    options.print_iteration = false;
end

% Optional iteration callback.  The field is ignored unless an entry point
% supplies it.
if isfield(qp_config,'nlp_callback') && ~isempty(qp_config.nlp_callback)
    options.iteration_callback = qp_config.nlp_callback;
end

% Let sqpmethod return a failed QP result to the SQP wrapper, so the caller
% can record the exception and apply the recovery policy.  This belongs on
% the qpsol layer: do not set error_on_fail on the nlpsol options.
qp_options = struct('error_on_fail',false);
if strcmpi(solver_name,'qpoases')
    if silent_output
        qp_options.printLevel = 'none';
    else
        qp_options.printLevel = 'medium';
    end
    if isfield(qp_config,'nWSR') && ~isempty(qp_config.nWSR)
        qp_options.nWSR = double(qp_config.nWSR);
    end
    if isfield(qp_config,'enableRegularisation') && ...
            logical(qp_config.enableRegularisation)
        qp_options.enableRegularisation = true;
    end
    % epsRegularisation is left out unless supplied, so qpOASES uses its
    % own default.
    if isfield(qp_config,'epsRegularisation') && ...
            ~isempty(qp_config.epsRegularisation)
        qp_options.epsRegularisation = double(qp_config.epsRegularisation);
    end
end
options.qpsol_options = qp_options;
end
