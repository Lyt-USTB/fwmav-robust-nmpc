function controller = build_nmpc_controller(cfg,name_suffix,max_iter, ...
    warm_start_enabled,qp_config)
%BUILD_NMPC_CONTROLLER Direct multiple-shooting implicit-trapezoid NMPC.

arguments
    cfg struct
    name_suffix (1,1) string = "nmpc"
    max_iter (1,1) double {mustBeInteger,mustBePositive} = 500
    warm_start_enabled (1,1) logical = true
    qp_config struct = struct
end
import casadi.*
nx = 12;
nu = 4;
Np = cfg.predictor.horizon;
Ts = cfg.predictor.sample_time;
nsub = 1;
if isfield(cfg.predictor,'discrete_substeps') && ...
        ~isempty(cfg.predictor.discrete_substeps)
    nsub = double(cfg.predictor.discrete_substeps);
end
assert(ismember(nsub,[1 5]), ...
    'Only one- and five-substep predictor maps are supported.');
h = Ts/nsub;
predictor = build_casadi_predictor(cfg,name_suffix);

% Input-rate limits are an optional constraint block, switched on through
% cfg.input_rate.
rate_constraints_enabled = false;
rate_constraints_soft_enabled = false;
rate_soft_rho = 0;
du_max = inf(nu,1);
if isfield(cfg,'input_rate') && isfield(cfg.input_rate,'enabled') && ...
        logical(cfg.input_rate.enabled)
    assert(isfield(cfg.input_rate,'du_max'), ...
        'cfg.input_rate.du_max is required when rate constraints are enabled.');
    du_max = double(cfg.input_rate.du_max(:));
    assert(numel(du_max)==nu && all(isfinite(du_max)) && all(du_max>0), ...
        'cfg.input_rate.du_max must be a positive finite 4-vector.');
    rate_constraints_enabled = true;
    if isfield(cfg.input_rate,'soft_enabled') && ...
            logical(cfg.input_rate.soft_enabled)
        rate_constraints_soft_enabled = true;
        if isfield(cfg.input_rate,'soft_rho')
            rate_soft_rho = double(cfg.input_rate.soft_rho);
        end
        assert(isfinite(rate_soft_rho) && rate_soft_rho>0, ...
            'cfg.input_rate.soft_rho must be positive when soft rate constraints are enabled.');
    end
end

% Inner-budget fields.  They are absent unless a caller asks for them.
inner_budget_enabled = false;
inner_budget_apply_to_gamma = false;
inner_budget_G_pinv = zeros(4,4);
inner_budget_K_att = zeros(3,3);
inner_budget_K_omega = zeros(3,3);
inner_budget_lower = double(cfg.input.lower(:));
inner_budget_upper = double(cfg.input.upper(:));
if isfield(cfg,'inner_budget') && ...
        isfield(cfg.inner_budget,'enabled') && ...
        logical(cfg.inner_budget.enabled)
    budget_cfg = cfg.inner_budget;
    assert(isfield(budget_cfg,'G_pinv') && isequal(size(budget_cfg.G_pinv),[4,4]), ...
        'Inner-budget G_pinv must be 4-by-4.');
    assert(isfield(budget_cfg,'K_att') && isequal(size(budget_cfg.K_att),[3,3]) && ...
        isfield(budget_cfg,'K_omega') && isequal(size(budget_cfg.K_omega),[3,3]), ...
        'Inner-budget gains are missing or malformed.');
    inner_budget_enabled = true;
    inner_budget_apply_to_gamma = isfield(budget_cfg,'apply_to_gamma') && ...
        logical(budget_cfg.apply_to_gamma);
    inner_budget_G_pinv = double(budget_cfg.G_pinv);
    inner_budget_K_att = double(budget_cfg.K_att);
    inner_budget_K_omega = double(budget_cfg.K_omega);
    if isfield(budget_cfg,'input_lower') && isfield(budget_cfg,'input_upper')
        inner_budget_lower = double(budget_cfg.input_lower(:));
        inner_budget_upper = double(budget_cfg.input_upper(:));
    end
    assert(numel(inner_budget_lower)==4 && numel(inner_budget_upper)==4 && ...
        all(inner_budget_lower<=inner_budget_upper), ...
        'Inner-budget bounds are malformed.');
end

X = MX.sym('X',nx,Np+1);
if nsub>1
    Z = MX.sym('Z',nx,(nsub-1)*Np);
else
    Z = MX.zeros(nx,0);
end
U = MX.sym('U',nu,Np);
if rate_constraints_soft_enabled
    S = MX.sym('S',nu,Np);
else
    S = MX.zeros(nu,0);
end
% The final nx-by-nx terminal weight is supplied as a run-time parameter so
% it can be rotated with the measured yaw without changing the NLP decision
% variables, constraints, stage cost, or DARE construction.
parameter_count = nx+nx*(Np+1)+nu+6+nx*nx;
parameter = MX.sym('parameter',parameter_count,1);
cursor = 0;
x_initial = parameter(cursor+(1:nx)); cursor = cursor+nx;
X_reference = reshape(parameter(cursor+(1:nx*(Np+1))),nx,Np+1);
cursor = cursor+nx*(Np+1);
u_previous = parameter(cursor+(1:nu)); cursor = cursor+nu;
w_hat = parameter(cursor+(1:6));
cursor = cursor+6;
P_terminal = reshape(parameter(cursor+(1:nx*nx)),nx,nx);

Sx_inverse = inv(cfg.cost.Sx);
Su_inverse = inv(cfg.cost.Su);
objective = 0;
dynamics_constraints = X(:,1)-x_initial;
previous = u_previous;
row_scales = ones(nx*(1+nsub*Np),1);
row = nx;
for k = 1:Np
    state_error = Sx_inverse*(X(:,k)-X_reference(:,k));
    input_error = Su_inverse*(U(:,k)-cfg.input.trim);
    input_increment = Su_inverse*(U(:,k)-previous);
    objective = objective+state_error'*cfg.cost.Q*state_error ...
        +input_error'*cfg.cost.R*input_error ...
        +input_increment'*cfg.cost.Rd*input_increment;
    x_left = X(:,k);
    for j = 1:nsub
        alpha_left = (j-1)/nsub;
        alpha_right = j/nsub;
        eta_left = (1-alpha_left)*X_reference(7:9,k) ...
            + alpha_left*X_reference(7:9,k+1);
        eta_right = (1-alpha_right)*X_reference(7:9,k) ...
            + alpha_right*X_reference(7:9,k+1);
        if j<nsub
            z_index = (k-1)*(nsub-1)+j;
            x_right = Z(:,z_index);
        else
            x_right = X(:,k+1);
        end
        f_left = predictor.rhs(x_left,U(:,k),w_hat,eta_left);
        f_right = predictor.rhs(x_right,U(:,k),w_hat,eta_right);
        dynamics_constraints = [dynamics_constraints;x_right-x_left ...
            - h/2*(f_left+f_right)]; %#ok<AGROW>
        row = row+nx;
        row_scales(row-2:row) = diag(cfg.plant.inertia);
        x_left = x_right;
    end
    previous = U(:,k);
end

if rate_constraints_soft_enabled
    % S is a nonnegative slack for each physical rate inequality.  The
    % slack is penalized but never changes the plant/predictor equations.
    objective = objective + rate_soft_rho*sum1(S(:));
end

% The first increment is measured from the actually applied command passed
% in u_previous; subsequent increments are between adjacent predicted
% commands.  These are bounded inequalities, separate from the equality
% dynamics block, so default row scaling remains an exact transformation of
% only the angular-rate defect rows.
if rate_constraints_enabled
    rate_values = MX.zeros(0,1);
    previous = u_previous;
    for k = 1:Np
        rate_values = [rate_values; U(:,k)-previous]; %#ok<AGROW>
        previous = U(:,k);
    end
    if rate_constraints_soft_enabled
        rate_constraints = [rate_values-S(:); rate_values+S(:)];
    else
        rate_constraints = rate_values;
    end
else
    rate_values = MX.zeros(0,1);
    rate_constraints = MX.zeros(0,1);
end

% Constrain the shared physical actuator box after the state-dependent
% predicted inner-loop increment.  This is a smooth state-related
% inequality block and reserves no fixed margin.
inner_budget_constraints = MX.zeros(0,1);
if inner_budget_enabled
    inner_budget_constraints = MX.zeros(0,1);
    Gpinv = DM(inner_budget_G_pinv);
    Katt = DM(inner_budget_K_att);
    Komega = DM(inner_budget_K_omega);
    for k = 1:Np
        eta_ref_k = X_reference(7:9,k);
        eta_k = X(7:9,k);
        omega_k = X(10:12,k);
        omega_cmd_k = Katt*(eta_ref_k-eta_k);
        tau_inner_k = -Komega*(omega_k-omega_cmd_k);
        delta_pred_k = Gpinv*[DM(zeros(1,1));tau_inner_k];
        inner_budget_constraints = [inner_budget_constraints; U(:,k)+delta_pred_k]; %#ok<AGROW>
    end
    inner_budget_lbg = repmat(inner_budget_lower,Np,1);
    inner_budget_ubg = repmat(inner_budget_upper,Np,1);
else
    inner_budget_lbg = zeros(0,1);
    inner_budget_ubg = zeros(0,1);
end
terminal_error = Sx_inverse*(X(:,end)-X_reference(:,end));
P_zero = compute_terminal_weight(cfg,predictor);
objective = objective+terminal_error'*P_terminal*terminal_error;

decision = [X(:);Z(:);U(:);S(:)];
% Every choice here is a fixed, positive, constant row transformation, so
% the feasible set and the objective are the same either way.
% cfg.constraint_row_scale_mode selects between them.
row_scale_mode = "default";
if isfield(cfg,'constraint_row_scale_mode') && ...
        ~isempty(cfg.constraint_row_scale_mode)
    row_scale_mode = lower(string(cfg.constraint_row_scale_mode));
end
assert(ismember(row_scale_mode,["default","none","reverse","jacobian_inf"]), ...
    'Unsupported constraint row scaling mode: %s',row_scale_mode);
switch row_scale_mode
    case "default"
        constraint_row_scale = row_scales;
    case "none"
        constraint_row_scale = ones(size(row_scales));
    case "reverse"
        constraint_row_scale = ones(size(row_scales));
        Jdiag = double(diag(cfg.plant.inertia));
        for k = 1:Np
            base = nx + (k-1)*nsub*nx;
            for j = 1:nsub
                rows = base + (j-1)*nx + (nx-2:nx);
                constraint_row_scale(rows) = 1./Jdiag;
            end
        end
    case "jacobian_inf"
        % Evaluate once at a deterministic trim/reference initial guess.
        % Rate and inner-budget rows are not part of this dynamic-row
        % normalization; they retain their original units below.
        x_nom = zeros(nx,Np+1);
        if nx >= 3
            x_nom(3,:) = 1.0;
        end
        z_nom = zeros(nx,(nsub-1)*Np);
        u_nom = repmat(double(cfg.input.trim(:)),1,Np);
        nS_nom = nu*Np*double(rate_constraints_soft_enabled);
        d_nom = [x_nom(:);z_nom(:);u_nom(:);zeros(nS_nom,1)];
        % The terminal-weight block is a runtime parameter, so use the
        % nominal psi=0 weight here too; the row-Jacobian evaluation then
        % has the same parameter dimension as the exported NLP functions.
        p_nom = [x_nom(:,1);x_nom(:);double(cfg.input.trim(:));zeros(6,1);P_zero(:)];
        raw_jacobian = jacobian(dynamics_constraints,decision);
        row_jacobian_function = Function( ...
            sprintf('row_jacobian_%s',char(name_suffix)), ...
            {decision,parameter},{raw_jacobian});
        J0 = full(row_jacobian_function(d_nom,p_nom));
        row_norm = max(abs(J0),[],2);
        row_norm(~isfinite(row_norm) | row_norm<=eps) = 1;
        constraint_row_scale = 1./row_norm;
end
scaled_dynamics_constraints = dynamics_constraints.*DM(constraint_row_scale);
if rate_constraints_enabled
    scaled_constraints = [scaled_dynamics_constraints;rate_constraints];
    raw_constraints = [dynamics_constraints;rate_constraints];
    n_rate_physical_constraints = nu*Np;
    if rate_constraints_soft_enabled
        n_rate_constraints = 2*n_rate_physical_constraints;
        rate_lbg = [-repmat(du_max,Np,1); -inf(n_rate_physical_constraints,1)];
        rate_ubg = [ inf(n_rate_physical_constraints,1); repmat(du_max,Np,1)];
    else
        n_rate_constraints = n_rate_physical_constraints;
        rate_lbg = repmat(-du_max,Np,1);
        rate_ubg = repmat(du_max,Np,1);
    end
else
    scaled_constraints = scaled_dynamics_constraints;
    raw_constraints = dynamics_constraints;
    n_rate_constraints = 0;
    rate_lbg = zeros(0,1);
    rate_ubg = zeros(0,1);
    n_rate_physical_constraints = 0;
end
if inner_budget_enabled
    scaled_constraints = [scaled_constraints;inner_budget_constraints];
    raw_constraints = [raw_constraints;inner_budget_constraints];
    n_inner_budget_constraints = 4*Np;
else
    n_inner_budget_constraints = 0;
end
n_dynamic_constraints = numel(constraint_row_scale);
n_constraints = n_dynamic_constraints+n_rate_constraints+n_inner_budget_constraints;
nlp = struct('x',decision,'p',parameter,'f',objective,'g',scaled_constraints);

nX = nx*(Np+1);
nZ = nx*(nsub-1)*Np;
nU = nu*Np;
nS = nu*Np*double(rate_constraints_soft_enabled);
if isempty(fieldnames(qp_config))
    % qpOASES exhausted both its iteration budget and one cold retry on this
    % problem, so the default QP plugin is CasADi's qrqp.
    qp_config = struct('solver','qrqp');
end
% The solver is SQP with a CasADi QP plugin selected by qp_config.  The
% prediction map is one implicit-trapezoid substep by default and can use
% five coupled substeps instead.  Native iteration output is captured per
% control step, so the record carries the SQP iteration count and every QP
% subproblem status.
options = make_sqp_options(max_iter,qp_config);
solver = nlpsol(sprintf('solver_%s',char(name_suffix)), ...
    'sqpmethod',nlp,options);
constraint_function = Function( ...
    sprintf('constraints_%s',char(name_suffix)), ...
    {decision,parameter},{scaled_constraints});
raw_constraint_function = Function( ...
    sprintf('raw_constraints_%s',char(name_suffix)), ...
    {decision,parameter},{raw_constraints});
% Read-only Jacobian handle, built once with the controller.  It never
% enters the NLP solver.
if isfield(cfg,'raw_jacobian_export') && ...
        logical(cfg.raw_jacobian_export)
    raw_constraint_jacobian_function = Function( ...
        sprintf('raw_constraint_jacobian_%s',char(name_suffix)), ...
        {decision,parameter},{jacobian(raw_constraints,decision)});
end
lbx = -inf(nX+nZ+nU+nS,1);
ubx = inf(nX+nZ+nU+nS,1);
for k = 1:Np
    indices = nX+nZ+(k-1)*nu+(1:nu);
    lbx(indices) = cfg.input.lower;
    ubx(indices) = cfg.input.upper;
end
if nS>0
    lbx(nX+nZ+nU+(1:nS)) = 0;
end
% Optional state boxes.  They are absent from the default configuration;
% when present the bounds apply to every boundary and intermediate state
% node.
if isfield(cfg,'nmpc_state_lower_override') && ...
        ~isempty(cfg.nmpc_state_lower_override)
    state_lo = double(cfg.nmpc_state_lower_override(:));
    state_hi = double(cfg.nmpc_state_upper_override(:));
    assert(numel(state_lo)==nx && numel(state_hi)==nx && ...
        all(state_lo<=state_hi), ...
        'Diagnostic state bounds must be ordered 12-vectors.');
    lbx(1:nX) = repmat(state_lo,Np+1,1);
    ubx(1:nX) = repmat(state_hi,Np+1,1);
    if nZ>0
        lbx(nX+(1:nZ)) = repmat(state_lo,nZ/nx,1);
        ubx(nX+(1:nZ)) = repmat(state_hi,nZ/nx,1);
    end
end
controller.name = char(name_suffix);
controller.ipopt_max_iter = max_iter; % compatibility alias for old reports
controller.max_iter = max_iter;
controller.solver_type = 'sqpmethod';
controller.qp_solver = char(options.qpsol);
controller.sqp_max_iter = max_iter;
controller.sqp_options = options;
controller.qp_config = qp_config;
if isfield(options,'qpsol_options') && ...
        isfield(options.qpsol_options,'nWSR')
    controller.qp_nWSR = double(options.qpsol_options.nWSR);
elseif strcmpi(controller.qp_solver,'qpoases')
    controller.qp_nWSR = 5*(nX+nU+n_constraints);
else
    controller.qp_nWSR = NaN;
end
controller.qp_enable_regularisation = ...
    strcmpi(controller.qp_solver,'qpoases') && ...
    isfield(options.qpsol_options,'enableRegularisation') && ...
    logical(options.qpsol_options.enableRegularisation);
if isfield(options,'hessian_approximation')
    controller.qp_hessian_type = string(options.hessian_approximation);
else
    controller.qp_hessian_type = "exact (sqpmethod default)";
end
controller.qp_n = nX+nZ+nU+nS;
controller.qp_m = n_constraints;
controller.solver = solver;
controller.constraint_function = constraint_function;
controller.raw_constraint_function = raw_constraint_function;
% Expose the already-constructed objective without changing its expression.
% Only the initial-guess candidate selector uses this handle.
objective_function = Function( ...
    sprintf('objective_%s',char(name_suffix)), ...
    {decision,parameter},{objective});
controller.objective_function = objective_function;
if exist('raw_constraint_jacobian_function','var')
    controller.raw_constraint_jacobian_function = raw_constraint_jacobian_function;
end
controller.constraint_row_scale = constraint_row_scale;
controller.constraint_row_scale_mode = char(row_scale_mode);
controller.predictor = predictor;
controller.nx = nx;
controller.nu = nu;
controller.Np = Np;
controller.nX = nX;
controller.nZ = nZ;
controller.nU = nU;
controller.nS = nS;
controller.n_slack = nS;
controller.n_dynamic_constraints = n_dynamic_constraints;
controller.n_rate_constraints = n_rate_constraints;
controller.n_rate_physical_constraints = n_rate_physical_constraints;
controller.rate_constraints_enabled = rate_constraints_enabled;
controller.rate_constraints_soft_enabled = rate_constraints_soft_enabled;
controller.rate_soft_rho = rate_soft_rho;
controller.input_rate_du_max = du_max;
controller.n_decision = nX+nZ+nU+nS;
controller.discrete_substeps = nsub;
controller.substep_time = h;
controller.parameter_count = parameter_count;
controller.terminal_weight_parameterized = true;
controller.lbx = lbx;
controller.ubx = ubx;
controller.lbg = [zeros(n_dynamic_constraints,1);rate_lbg;inner_budget_lbg];
controller.ubg = [zeros(n_dynamic_constraints,1);rate_ubg;inner_budget_ubg];
controller.n_inner_budget_constraints = n_inner_budget_constraints;
controller.inner_budget_enabled = inner_budget_enabled;
controller.inner_budget_apply_to_gamma = inner_budget_apply_to_gamma;
controller.inner_budget_G_pinv = inner_budget_G_pinv;
controller.inner_budget_K_att = inner_budget_K_att;
controller.inner_budget_K_omega = inner_budget_K_omega;
controller.inner_budget_lower = inner_budget_lower;
controller.inner_budget_upper = inner_budget_upper;
controller.P = P_zero;
if isfield(cfg,'cost') && isfield(cfg.cost,'terminal_kappa')
    controller.terminal_kappa = cfg.cost.terminal_kappa;
else
    controller.terminal_kappa = 1;
end
if isfield(cfg,'cost') && isfield(cfg.cost,'alpha_f')
    controller.alpha_f = cfg.cost.alpha_f;
else
    controller.alpha_f = NaN;
end
controller.cfg = cfg;
controller.nlp = nlp;
% These field names let a reader tell a primal warm start from a cold
% retry.  sqpmethod consumes neither IPOPT barrier parameters nor dual
% warm-start fields.
controller.ipopt_warm_start_enabled = warm_start_enabled;
controller.ipopt_warm_start = struct('warm_start_init_point','no');
controller.sqp_warm_start_enabled = warm_start_enabled;
controller.sqp_log_directory = fullfile(fileparts(mfilename('fullpath')), ...
    'results','sqp_logs');
controller.sqp_log_prefix = char(name_suffix);

% Optional callback metadata, present only when the caller asks for the NLP
% callback recorder.  It affects neither the solver nor the NLP.
if isfield(qp_config,'nlp_callback') && ~isempty(qp_config.nlp_callback)
    controller.nlp_callback = qp_config.nlp_callback;
    if isfield(qp_config,'nlp_callback_directory')
        controller.nlp_callback_directory = char(qp_config.nlp_callback_directory);
    else
        controller.nlp_callback_directory = '';
    end
    if isfield(qp_config,'nlp_callback_prefix')
        controller.nlp_callback_prefix = char(qp_config.nlp_callback_prefix);
    else
        controller.nlp_callback_prefix = char(name_suffix);
    end
end
end
