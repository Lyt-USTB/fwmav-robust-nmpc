function result = run_tracking_simulation(scenario,controller_name,options)
%RUN_TRACKING_SIMULATION Closed-loop tracking simulation driver.

arguments
    scenario (1,1) string {mustBeMember(scenario, ...
        ["sphere","wall","figure8","spiral"])}
    controller_name (1,1) string {mustBeMember(controller_name, ...
        ["DOBNMPC","NMPC","MPC","PID"])}
    options struct = struct
end
options = option_defaults(options);
root = fileparts(mfilename('fullpath'));
if strlength(options.output_directory)==0
    options.output_directory = string(fullfile(root,'results'));
end
addpath(fullfile(root,'aero'));
% Leave the map unset unless the caller names one: simulation_config holds
% the active lookup table, and having a second default here can only
% disagree with it.
plant_cfg = simulation_config(options.lut_path);
options.lut_path = string(plant_cfg.predictor.lut_path);
% An explicit override replaces the default airflow amplitudes that the
% nonideality constructor would otherwise use.
if isfield(options,'nonideal_override') && ...
        isstruct(options.nonideal_override) && ...
        ~isempty(fieldnames(options.nonideal_override))
    plant_cfg.nonideal_override = options.nonideal_override;
end
% Select the relaxed derived-attitude state cost without touching any other
% cost or model term.
if isfield(options,'relaxed_attitude_enabled')
    plant_cfg.cost.relaxed_attitude.enabled = ...
        logical(options.relaxed_attitude_enabled);
    if plant_cfg.cost.relaxed_attitude.enabled
        plant_cfg.cost.Q = plant_cfg.cost.relaxed_attitude.Q_relaxed;
    else
        plant_cfg.cost.Q = plant_cfg.cost.relaxed_attitude.Q_uniform;
    end
end
% Run-local Gamma6 domain monitor.
gamma6_domain_monitor('reset');
if strlength(options.domain_log_path)>0
    gamma6_domain_monitor('set_log_path',char(options.domain_log_path));
end
% Apply the horizon and substep overrides to both the plant-side cascade and
% the predictor before either controller is constructed.
if isfinite(options.predictor_horizon)
    assert(options.predictor_horizon>=1 && ...
        options.predictor_horizon==round(options.predictor_horizon), ...
        'predictor_horizon must be a positive integer or NaN.');
    plant_cfg.predictor.horizon = options.predictor_horizon;
end
% Change the predictor's internal trapezoid substep count only.  An empty or
% NaN value leaves the configured count in place.
if isfinite(options.predictor_substeps_override)
    assert(ismember(options.predictor_substeps_override,[1 5]), ...
        'predictor_substeps_override must be 1 or 5.');
    plant_cfg.predictor.discrete_substeps = ...
        options.predictor_substeps_override;
end
if ~isempty(options.K_eta_override)
    assert(isequal(size(options.K_eta_override),[3 3]) && ...
        all(isfinite(options.K_eta_override),'all') && ...
        norm(options.K_eta_override-diag(diag(options.K_eta_override)),inf)==0 && ...
        all(diag(options.K_eta_override)>0), ...
        'K_eta_override must be a positive diagonal 3-by-3 matrix.');
    plant_cfg.attitude_inner.K_att = options.K_eta_override;
    plant_cfg.predictor.K_att = options.K_eta_override;
end
if ~isempty(options.K_omega_override)
    assert(isequal(size(options.K_omega_override),[3 3]) && ...
        all(isfinite(options.K_omega_override),'all') && ...
        norm(options.K_omega_override-diag(diag(options.K_omega_override)),inf)==0 && ...
        all(diag(options.K_omega_override)>0), ...
        'K_omega_override must be a positive diagonal 3-by-3 matrix.');
    plant_cfg.attitude_inner.base_rate_gains_Nms_per_rad = ...
        diag(options.K_omega_override);
    plant_cfg.attitude_inner.K_omega = options.K_omega_override;
    plant_cfg.rate_inner.base_gains_Nms_per_rad = ...
        diag(options.K_omega_override);
    plant_cfg.rate_inner.K_omega = options.K_omega_override;
    plant_cfg.predictor.K_omega = options.K_omega_override;
end
enabled = complete_enabled(options.enabled);
if isnan(options.random_seed)
    random_seed = plant_cfg.random_seed;
else
    random_seed = options.random_seed;
end
nonideal = make_nonideal_conditions(plant_cfg,enabled, ...
    options.gust_window_s);
nonideal.added_mass_enabled = options.added_mass_enabled;
nonideal.added_mass_h = plant_cfg.plant.integration_step;
control_cfg = plant_cfg;
% Optional JIT compilation of the CasADi graphs.  It needs a C compiler and
% does not affect the results, so it is off unless asked for.
if options.casadi_codegen_jit
    control_cfg.predictor.casadi_codegen_jit = true;
end
% Expose the same physical allocator the inner loop uses to the predictor
% and observer equations.  The plant-side inner loop is not affected.
if options.inner_as_input_enabled
    trim_eff = load_trim_effectiveness();
    control_cfg.predictor.inner_as_input = struct( ...
        'enabled',true,'P_inner',double(trim_eff.pseudoinverse));
else
    control_cfg.predictor.inner_as_input = struct('enabled',false);
end
control_cfg.predictor.smooth_saturation = struct( ...
    'enabled',options.smooth_saturation_enabled);
% Override the input-increment penalty and use the same R+Q_Delta matrix
% when recomputing the local DARE.
if ~isempty(options.Q_Delta_override)
    q_delta = double(options.Q_Delta_override);
    assert(isequal(size(q_delta),[4 4]) && all(isfinite(q_delta),'all') && ...
        norm(q_delta-q_delta','fro')==0 && min(eig(q_delta))>0, ...
        'Q_Delta_override must be a finite symmetric positive-definite 4-by-4 matrix.');
    control_cfg.cost.Rd = q_delta;
    control_cfg.cost.dare_R_override = control_cfg.cost.R + q_delta;
end
if options.input_rate_enabled
    control_cfg.input_rate.enabled = true;
    control_cfg.input_rate.du_max = options.input_rate_du_max(:);
    control_cfg.input_rate.soft_enabled = logical(options.input_rate_soft_enabled);
    control_cfg.input_rate.soft_rho = options.input_rate_soft_rho;
end
if enabled.param_mismatch
    control_cfg = apply_predictor_mismatch(control_cfg);
end
if isfinite(options.lambda_tau_override)
    assert(options.lambda_tau_override>0, ...
        'lambda_tau_override must be positive or NaN.');
    control_cfg.observer.lambda_torque = options.lambda_tau_override;
    control_cfg.observer.Lambda = diag([ ...
        repmat(control_cfg.observer.lambda_force,3,1); ...
        repmat(options.lambda_tau_override,3,1)]);
end
% Predictor-only velocity torque model.
if isfield(options,'velocity_torque') && ...
        isstruct(options.velocity_torque) && ...
        isfield(options.velocity_torque,'enabled') && ...
        logical(options.velocity_torque.enabled)
    control_cfg.predictor.velocity_torque = options.velocity_torque;
end

% Keep the physical mechanism envelope in plant_cfg while constraining the
% Gamma6-based NMPC decision variables to an interior subset of the
% calibrated frequency domain.  The high-rate inner loop continues to use
% the actual [1.53,17.48] Hz mechanism bounds.
controller_cfg = control_cfg;
uses_nmpc_frequency_margin = options.nmpc_frequency_margin_enabled && ...
    any(controller_name==["DOBNMPC","NMPC"]);
if uses_nmpc_frequency_margin
    controller_cfg.input.lower(1:2) = options.nmpc_frequency_lower_Hz;
    controller_cfg.input.upper(1:2) = options.nmpc_frequency_upper_Hz;
    assert(all(controller_cfg.input.lower<=controller_cfg.input.trim) && ...
        all(controller_cfg.input.trim<=controller_cfg.input.upper), ...
        'The NMPC frequency margin excludes the trim command.');
end
% Alter the prediction NLP input box only; the plant-side physical mechanism
% limits are untouched.  Empty bounds leave the box as configured.
if ~isempty(options.nmpc_input_lower_override)
    controller_cfg.input.lower = options.nmpc_input_lower_override(:);
    controller_cfg.input.upper = options.nmpc_input_upper_override(:);
    assert(all(controller_cfg.input.lower<=controller_cfg.input.upper), ...
        'Input-box override is not ordered.');
end
% Reserve delta_p actuator travel in the predictor input box only; the
% plant-side mechanism limits are untouched.
if options.inner_as_input_reserve_margin_enabled
    reserve_margin = options.inner_as_input_reserve_margin_m;
    angle_limit = min(abs(controller_cfg.input.lower(3)),abs(controller_cfg.input.upper(3)));
    assert(isfinite(reserve_margin) && reserve_margin>=0 && reserve_margin<angle_limit, ...
        'Invalid reserve margin.');
    controller_cfg.input.lower(3) = -angle_limit+reserve_margin;
    controller_cfg.input.upper(3) =  angle_limit-reserve_margin;
    controller_cfg.inner_as_input_reserve_margin = struct( ...
        'enabled',true,'m',reserve_margin);
else
    controller_cfg.inner_as_input_reserve_margin = struct( ...
        'enabled',false,'m',0);
end
% Optional state boxes apply to the prediction NLP only.
if ~isempty(options.nmpc_state_lower_override)
    controller_cfg.nmpc_state_lower_override = ...
        options.nmpc_state_lower_override(:);
    controller_cfg.nmpc_state_upper_override = ...
        options.nmpc_state_upper_override(:);
end
% Constraint-row scaling for the angular-rate inertia rows, selected by
% cfg.constraint_row_scale_mode.
if strlength(string(options.constraint_row_scale_mode))>0 && ...
        lower(string(options.constraint_row_scale_mode))~="inherit"
    controller_cfg.constraint_row_scale_mode = ...
        lower(string(options.constraint_row_scale_mode));
end
% Inner-budget metadata is attached to the controller configuration only;
% the physical plant limits stay the shared actuator box.
inner_budget_mode_selected = "";
if isfield(options,'inner_budget_mode') && ...
        strlength(string(options.inner_budget_mode))>0
    inner_budget_mode_selected = lower(string(options.inner_budget_mode));
    assert(ismember(inner_budget_mode_selected,["inner_only","inner_and_gamma"]), ...
        'Unsupported inner-budget mode.');
    trim_effectiveness = load_trim_effectiveness();
    controller_cfg.inner_budget = struct( ...
        'enabled',true, ...
        'apply_to_gamma',inner_budget_mode_selected=="inner_and_gamma", ...
        'G_pinv',double(trim_effectiveness.pseudoinverse), ...
        'K_att',double(controller_cfg.predictor.K_att), ...
        'K_omega',double(controller_cfg.predictor.K_omega), ...
        'input_lower',double(plant_cfg.input.lower(:)), ...
        'input_upper',double(plant_cfg.input.upper(:)));
end

if ~isempty(fieldnames(options.reference_override))
    reference = options.reference_override;
else
    reference = make_reference(scenario,plant_cfg,options.duration_s);
end
if isnan(options.duration_s)
    if isfield(reference,'simulation_duration_s')
        duration_s = reference.simulation_duration_s;
    else
        duration_s = reference.control_time(end);
    end
else
    duration_s = options.duration_s;
end
% The gust window defaults to the middle third of the task, taken from the
% duration of the reference itself so it cannot drift from the trajectory.
if enabled.step_gust && ~all(isfinite(options.gust_window_s))
    options.gust_window_s = [duration_s/3, duration_s/2];
    nonideal.gust_start_s = options.gust_window_s(1);
    nonideal.gust_end_s = options.gust_window_s(2);
end
if enabled.step_gust
    assert(all(isfinite(options.gust_window_s)) ...
        && options.gust_window_s(2)>options.gust_window_s(1), ...
        'The gust window must be a finite, increasing [T1,T2].');
end
Ts = plant_cfg.predictor.sample_time;
h = plant_cfg.plant.integration_step;
% How many control intervals fit inside the reference.  Rounding up would put
% the last step past the end of the trajectory, into the prediction tail that
% the tracking metrics deliberately exclude, so the count is truncated.  The
% tolerance keeps a duration that divides exactly from losing its last step to
% the floating-point division.  A caller may name the count instead.
if isfinite(options.control_steps_override)
    assert(options.control_steps_override>=1 && ...
        options.control_steps_override==round(options.control_steps_override), ...
        'control_steps_override must be a positive integer.');
    control_steps = min(round(options.control_steps_override), ...
        numel(reference.control_time)-1);
else
    control_steps = min(floor(duration_s/Ts+1e-9), ...
        numel(reference.control_time)-1);
end
plant_steps = round(Ts/h);
assert(control_steps>=1,'Simulation duration is shorter than one interval.');
% The PID path is a three-level 20-Hz controller.  The plant itself stays
% integrated on the 0.5-ms grid.
pid_cascade_enabled = controller_name=="PID";
pid_cascade_high_rate_enabled = false;
pid_rebuild_enabled = pid_cascade_enabled;
if pid_cascade_high_rate_enabled
    pid_cascade_substeps = 25;
    pid_cascade_dt_s = Ts/pid_cascade_substeps;
    pid_cascade_plant_group = round(pid_cascade_dt_s/h);
    assert(pid_cascade_plant_group>=1 && ...
        abs(pid_cascade_plant_group*h-pid_cascade_dt_s)<=1e-12 && ...
        pid_cascade_plant_group*pid_cascade_substeps==plant_steps, ...
        'High-rate PID requires 25 exact 2-ms updates per control interval.');
else
    pid_cascade_substeps = 1;
    pid_cascade_dt_s = Ts;
    pid_cascade_plant_group = plant_steps;
end

controller_tag = controller_name+"_"+scenario;
if strlength(options.run_label)>0
    controller_tag = controller_tag+"_"+options.run_label;
end
if options.physical_gate_enabled && strlength(options.physical_gate_log_path)==0
    options.physical_gate_log_path = string(fullfile( ...
        options.output_directory,controller_tag+"_physical_gate_candidates.csv"));
end

% Controller graph reuse is off by default.  The cache holds only
% scene-independent CasADi objects; every invocation still builds fresh
% plant, reference, filter, observer and random-stream state below.
controller_cache_enabled = logical(options.controller_cache_enabled);
if controller_cache_enabled
    assert(strlength(options.controller_cache_key)>0, ...
        'controller_cache_key is required when controller_cache_enabled is true.');
end

% The predictive controllers fall back to IPOPT when the SQP step is not
% accepted, so the recovery controller is built alongside the SQP one.
use_recovery_solver = options.solver_fallback_enabled && ...
    any(controller_name==["DOBNMPC","NMPC"]);

cache_key = char(options.controller_cache_key);
controller_cache_hit = false;
cache_entry = [];
if ~isempty(cache_entry)
    controller = cache_entry.controller;
    ipopt_controller = cache_entry.ipopt_controller;
    controller_cache_hit = true;
else
    switch controller_name
        case {"DOBNMPC","NMPC"}
            controller = build_nmpc_controller(controller_cfg, ...
                controller_tag, ...
                options.sqp_max_iter,true,options.qp_config);
        case "MPC"
            controller = build_ltv_mpc_controller(control_cfg, ...
                controller_tag);
        case "PID"
            controller = build_pid_controller(control_cfg);
            % Optional PID-only gain overrides; the default is empty.
            if isstruct(options.pid_override) && ~isempty(fieldnames(options.pid_override))
                controller = apply_pid_override(controller,options.pid_override);
            end
    end
    % Build the IPOPT recovery controller for the predictive controllers.
    if use_recovery_solver
            ipopt_controller = build_nmpc_ipopt_controller(controller, ...
                controller_tag+"_ipopt",options.ipopt_fallback_max_iter);
    else
        ipopt_controller = struct;
    end
end
% The solver diary prefix is run-specific even when the underlying CasADi
% objects are reused.  This only affects diagnostics and never the NLP.
if controller_cache_hit
    if isfield(controller,'sqp_log_prefix')
        controller.sqp_log_prefix = char(controller_tag);
    end
    if isstruct(ipopt_controller) && isfield(ipopt_controller,'sqp_log_prefix')
        ipopt_controller.sqp_log_prefix = char(controller_tag+"_ipopt");
    end
end

% The predictor and the plant share the actuator command coordinates, but
% the high-rate attitude/rate cascade is a plant-side execution layer.  It
% is deliberately constructed once, outside the receding-horizon loop, and
% is evaluated at every 0.5-ms plant step below.
inner = build_attitude_inner_loop(plant_cfg,1);
% A saved initialization may be injected so a run can be reproduced exactly.
% The default path is empty and keeps the 32-wingbeat settling below.
initialization_injection = load_initialization_injection_local( ...
    options.initialization_injection_path);
if initialization_injection.enabled
    if isfinite(options.random_seed)
        assert(options.random_seed == initialization_injection.random_seed, ...
            'Initialization injection random_seed disagrees with options.random_seed.');
    end
    random_seed = initialization_injection.random_seed;
end
stream = RandStream('mt19937ar','Seed',random_seed);
x_before_settling = [reference.control_state(:,1);0;0];
% The initial-state perturbation defaults to an exact zero vector.  An
% injected initialization is exact and takes no further perturbation.
assert(numel(options.initial_state_perturbation)==14, ...
    'initial_state_perturbation must have 14 components.');
if initialization_injection.enabled
    assert(all(options.initial_state_perturbation==0), ...
        'initial_state_perturbation must be zero with initialization injection.');
    x_before_settling = initialization_injection.initial_state_before_settling;
    settling = initialization_injection.settling;
    x = initialization_injection.state;
    assert(max(abs(x-settling.state))==0, ...
        'Injected state does not match settling.state.');
    assert(max(abs(settling.last_period_state(:)- ...
        initialization_injection.settling_last_period_state(:)))==0, ...
        'Injected settling history does not match settling.last_period_state.');
    assert(max(abs(settling.state(13:14)- ...
        initialization_injection.settling_phase_rad))==0, ...
        'Injected settling phases do not match settling.state.');
else
    x_before_settling = x_before_settling + options.initial_state_perturbation(:);
end
rate_feedback_filter_enabled = options.rate_feedback_filter_mode~="none";
if initialization_injection.enabled && ...
        isfield(settling,'rate_feedback_filter_enabled')
    % An injected checkpoint restores the filter configuration recorded
    % with it; otherwise the options path is used.
    rate_feedback_filter_enabled = logical(settling.rate_feedback_filter_enabled);
end
settling_filter_config = struct('enabled',rate_feedback_filter_enabled, ...
    'mode',options.rate_feedback_filter_mode, ...
    'cutoff_frequency_Hz',options.rate_feedback_filter_cutoff_Hz, ...
    'center_frequency_Hz',options.rate_feedback_filter_center_Hz, ...
    'Q',options.rate_feedback_filter_Q);
if ~initialization_injection.enabled
    settling = settle_hover_periodic_state(plant_cfg,inner,32, ...
        reference.control_state(7:9,1),settling_filter_config,x_before_settling);
    x = settling.state;
end
% The settling helper locks the scenario's t=0 position/velocity while the
% attitude, body rates, and wing phases reach the periodic state.
state_filter = initialize_wingbeat_state_filter(plant_cfg, ...
    settling.last_period_state,options.outer_state_filter_mode);
x_bar = state_filter.x_bar;
filter_anchor_yaw_unwrap_enabled = ...
    logical(options.filter_anchor_yaw_unwrap.enabled);
filter_anchor_reanchor_settings = options.filter_anchor_reanchor;
filter_anchor_reanchor_enabled = logical(filter_anchor_reanchor_settings.enabled);
filter_anchor_reanchor_settings.controller_name = char(controller_name);
psi_continuous = NaN;
if filter_anchor_yaw_unwrap_enabled
    psi_continuous = x_bar(9);
    x_bar(9) = psi_continuous;
end
if initialization_injection.enabled
    assert(isfield(settling,'rate_feedback_filter_state'), ...
        'Injected settling record lacks rate_feedback_filter_state.');
    rate_feedback_filter_state = settling.rate_feedback_filter_state;
elseif rate_feedback_filter_enabled && isfield(settling,'rate_feedback_filter_state')
    rate_feedback_filter_state = settling.rate_feedback_filter_state;
else
    rate_feedback_filter_state = struct('enabled',false,'mode','none');
end
attitude_feedback_filter_enabled = ...
    options.attitude_feedback_filter_mode~="none";
if initialization_injection.enabled
    attitude_feedback_filter_state = ...
        initialization_injection.initial_attitude_feedback_filter_state;
elseif attitude_feedback_filter_enabled
    % Use the same settled-period attitude history as the outer SO(3)
    % preprocessor.  This makes the optional diagnostic filter causal and
    % removes a synthetic zero-history transient at t=0.
    attitude_feedback_filter_state = initialize_attitude_feedback_filter( ...
        options.attitude_feedback_filter_mode,plant_cfg.plant.integration_step, ...
        settling.last_period_state(7:9,:), ...
        options.attitude_feedback_filter_centres_Hz, ...
        options.attitude_feedback_filter_Q,options.attitude_feedback_filter_axes);
else
    attitude_feedback_filter_state = struct('enabled',false,'mode','none');
end
if initialization_injection.enabled
    z_observer = initialization_injection.initial_observer_z;
elseif controller_name=="DOBNMPC"
    z_observer = zero_residual_observer_state_local(x_bar,control_cfg);
else
    z_observer = zeros(6,1);
end
% An injected checkpoint is a complete controller and plant initialization
% record.  It restores the settled applied input rather than restarting the
% previous-input memory at trim.
if initialization_injection.enabled && ...
        isfield(settling,'last_applied_input')
    u_previous = double(settling.last_applied_input(:));
    u_observer_previous = double(settling.last_applied_input(:));
else
    u_previous = controller_cfg.input.trim;
    u_observer_previous = controller_cfg.input.trim;
end
% Keep value copies of the states actually presented to the first control
% interval, so the filter state can be checked without touching the
% dynamics.
initial_rate_feedback_filter_state_used = rate_feedback_filter_state;
initial_attitude_feedback_filter_state_used = attitude_feedback_filter_state;
initial_observer_z_used = z_observer;
% Keep the plant state from the preceding 0.5-ms sample for the
% backward-difference added-mass term.  The first sample has no previous
% state and therefore zero added mass.
if isfield(nonideal,'added_mass_enabled') && logical(nonideal.added_mass_enabled)
    added_mass_previous_x = [];
else
    added_mass_previous_x = zeros(0,1);
end
% Keep the observer's nominal input separate from the outer-loop warm start.
% The latter is the NMPC command, whereas Section V-C requires the former
% to be the actuator reference actually applied to the plant (after the
% inner-loop saturation).  It is initialized at trim and updated with the
% mean of the high-rate applied reference after each control interval.
warm = struct;
% Only an accepted, non-retained solve is eligible as the shifted previous
% optimal sequence for the forward-roll initial guess.
has_previous_optimal = false;
pid_state = struct;
pid_boundary_attitude_error_deg = zeros(3,1);
pid_boundary_attitude_error_initialized = false;
pid_cascade_call_count_history = zeros(1,control_steps);
pid_cascade_dt_history = repmat(pid_cascade_dt_s,1,control_steps);
% Optional records of the raw state and noisy measurement each 500-Hz PID
% update sees.  These arrays exist only on that route.
if pid_cascade_high_rate_enabled
    pid_high_rate_capacity = control_steps*pid_cascade_substeps;
    pid_high_rate_state_history = nan(12,pid_high_rate_capacity);
    pid_high_rate_measurement_history = nan(12,pid_high_rate_capacity);
    pid_high_rate_time_history = nan(1,pid_high_rate_capacity);
    pid_high_rate_u_raw_history = nan(4,pid_high_rate_capacity);
    pid_high_rate_u_applied_history = nan(4,pid_high_rate_capacity);
    pid_high_rate_control_step_history = nan(1,pid_high_rate_capacity);
    pid_high_rate_update_count = 0;
else
    pid_high_rate_capacity = 0;
    pid_high_rate_state_history = zeros(12,0);
    pid_high_rate_measurement_history = zeros(12,0);
    pid_high_rate_time_history = zeros(1,0);
    pid_high_rate_u_raw_history = zeros(4,0);
    pid_high_rate_u_applied_history = zeros(4,0);
    pid_high_rate_control_step_history = zeros(1,0);
    pid_high_rate_update_count = 0;
end
% Retain the outer-rate PID quantities at the same 20-Hz
% boundary as the command.  These arrays are populated only on the PID path
% and do not participate in any plant or controller calculation.
pid_attitude_error_deg_history = nan(3,control_steps);
pid_attitude_error_rate_degps_history = nan(3,control_steps);
pid_rate_error_degps_history = nan(3,control_steps);
pid_torque_command_B_history = nan(3,control_steps);
pid_rate_filter_output_radps_history = nan(3,control_steps);
% Record the physical quantities of the PID cascade for inspection.
pid_acceleration_command_history = nan(3,control_steps);
pid_thrust_specific_history = nan(1,control_steps);
pid_rotation_error_history = nan(3,control_steps);
pid_omega_error_history = nan(3,control_steps);
state = nan(14,control_steps+1);
averaged_state = nan(12,control_steps+1);
measured_state = nan(12,control_steps);
reference_state = nan(12,control_steps+1);
input_raw = nan(4,control_steps);
input_applied = nan(4,control_steps);
input_plant_mean = nan(4,control_steps);
plant_mean_wrench_B = nan(6,control_steps);
plant_mean_total_wrench_B = nan(6,control_steps);
added_mass_mean_wrench_B = nan(6,control_steps);
predictor_wrench_B = nan(6,control_steps);
observer_nominal_input = nan(4,control_steps);
observer_nominal_wrench_B = nan(6,control_steps);
w_hat_history = nan(6,control_steps);
inner_torque_B = nan(3,control_steps);
% Record the peak absolute and signed inner-loop torque over the 0.5-ms
% plant samples of each control interval.  The inner_torque_B field carries
% the interval mean instead.
inner_torque_peak_abs_B = nan(3,control_steps);
inner_torque_peak_signed_B = nan(3,control_steps);
inner_omega_command_B = nan(3,control_steps);
filter_anchor_psi_continuous_history = nan(1,control_steps+1);
filter_anchor_theta_log_history = nan(1,control_steps+1);
filter_anchor_reanchor_events = repmat(struct('step',0,'time_s',0, ...
    'theta_before_rad',NaN,'theta_after_rad',NaN, ...
    'R0_old_euler',nan(3,1),'R0_new_euler',nan(3,1), ...
    'continuity_residual_rad',NaN,'B2_residual_rad',NaN),0,1);
filter_anchor_reanchor_continuity_history = nan(1,control_steps);
rate_feedback_omega_B = nan(3,control_steps);
% Keep the complete input tuple handed to the first physical inner-loop
% call.  These value copies take part in no calculation.
first_inner_input_captured = false;
first_inner_u_outer = nan(4,1);
first_inner_eta_measured = nan(3,1);
first_inner_omega_rate_feedback = nan(3,1);
first_inner_eta_reference = nan(3,1);
% Optional raw 0.5-ms record of the first three control intervals.  The
% arrays and the extra plant_rhs call exist only when this is switched on.
boundary_record_enabled = isfield(options,'boundary_record_enabled') && ...
    logical(options.boundary_record_enabled);
if boundary_record_enabled
    boundary_record_capacity = control_steps*plant_steps;
    boundary_record_count = 0;
    boundary_record_time = nan(1,boundary_record_capacity);
    boundary_record_control_step = nan(1,boundary_record_capacity);
    boundary_record_plant_index = nan(1,boundary_record_capacity);
    boundary_record_phase = nan(2,boundary_record_capacity);
    boundary_record_x = nan(12,boundary_record_capacity);
    boundary_record_x_next = nan(12,boundary_record_capacity);
    boundary_record_R = nan(3,3,boundary_record_capacity);
    boundary_record_u_outer = nan(4,boundary_record_capacity);
    boundary_record_delta_physical = nan(4,boundary_record_capacity);
    boundary_record_u_unsaturated = nan(4,boundary_record_capacity);
    boundary_record_u_applied = nan(4,boundary_record_capacity);
    boundary_record_attitude_error = nan(3,boundary_record_capacity);
    boundary_record_omega_command_B = nan(3,boundary_record_capacity);
    boundary_record_tau_inner_B = nan(3,boundary_record_capacity);
    boundary_record_aero_wrench_B = nan(6,boundary_record_capacity);
    boundary_record_v_B = nan(3,boundary_record_capacity);
    boundary_record_boundary_xbar = nan(12,control_steps+1);
    boundary_record_boundary_measurement = nan(12,control_steps);
    boundary_record_boundary_reference = nan(12,control_steps);
else
    boundary_record_capacity = 0;
    boundary_record_count = 0;
    boundary_record_time = zeros(1,0);
    boundary_record_control_step = zeros(1,0);
    boundary_record_plant_index = zeros(1,0);
    boundary_record_phase = zeros(2,0);
    boundary_record_x = zeros(12,0);
    boundary_record_x_next = zeros(12,0);
    boundary_record_R = zeros(3,3,0);
    boundary_record_u_outer = zeros(4,0);
    boundary_record_delta_physical = zeros(4,0);
    boundary_record_u_unsaturated = zeros(4,0);
    boundary_record_u_applied = zeros(4,0);
    boundary_record_attitude_error = zeros(3,0);
    boundary_record_omega_command_B = zeros(3,0);
    boundary_record_tau_inner_B = zeros(3,0);
    boundary_record_aero_wrench_B = zeros(6,0);
    boundary_record_v_B = zeros(3,0);
    boundary_record_boundary_xbar = zeros(12,0);
    boundary_record_boundary_measurement = zeros(12,0);
    boundary_record_boundary_reference = zeros(12,0);
end
attitude_feedback_raw_eta = zeros(3,0);
attitude_feedback_filtered_eta = zeros(3,0);
attitude_feedback_count = 0;
if attitude_feedback_filter_enabled
    attitude_feedback_capacity = control_steps*plant_steps+1;
    attitude_feedback_raw_eta = nan(3,attitude_feedback_capacity);
    attitude_feedback_filtered_eta = nan(3,attitude_feedback_capacity);
    attitude_feedback_count = 1;
    attitude_feedback_raw_eta(:,1) = x(7:9);
    attitude_feedback_filtered_eta(:,1) = attitude_feedback_filter_state.last_output_eta;
end
inner_saturation_fraction = nan(control_steps,1);
% Per-step records of the initial guess and of the solver outcome.
initial_guess_rate_violation_history = nan(control_steps,1);
initial_guess_box_violation_history = nan(control_steps,1);
initial_guess_dynamic_violation_history = nan(control_steps,1);
initial_guess_inner_budget_violation_history = nan(control_steps,1);
initial_guess_source_history = strings(control_steps,1);
solver_converged = false(control_steps,1);
solver_used_history = strings(control_steps,1);
solver_fallback_history = false(control_steps,1);
solver_fallback_reason_history = strings(control_steps,1);
solver_inf_pr_history = nan(control_steps,1);
solver_inf_du_history = nan(control_steps,1);
solver_iterations_history = nan(control_steps,1);
solver_objective_history = nan(control_steps,1);
solver_status_history = strings(control_steps,1);
% Keep the intermediate cold-SQP retry independently of the solver tier
% ultimately applied to the plant.
sqp_cold_used_history = false(control_steps,1);
sqp_cold_accepted_history = false(control_steps,1);
sqp_cold_status_history = strings(control_steps,1);
sqp_cold_iterations_history = nan(control_steps,1);
sqp_cold_inf_pr_history = nan(control_steps,1);
sqp_cold_inf_du_history = nan(control_steps,1);
sqp_cold_objective_history = nan(control_steps,1);
sqp_cold_exception_history = strings(control_steps,1);
% Keep the SQP and QP exception text and the per-step QP ledger in both the
% MAT result and the control-step CSV.
exception_text_history = strings(control_steps,1);
qp_count_history = zeros(control_steps,1);
qp_failure_count_history = zeros(control_steps,1);
qp_status_summary_history = strings(control_steps,1);
qp_iteration_summary_history = strings(control_steps,1);
qp_records_history = cell(control_steps,1);
ipopt_status_history = strings(control_steps,1);
% Optional retention of the exact primal and parameter pairs the controller
% returns.  These stay empty unless switched on.
if options.solution_capture_history
    solution_capture_solution_decision_history = cell(control_steps,1);
    solution_capture_solution_parameter_history = cell(control_steps,1);
else
    solution_capture_solution_decision_history = cell(0,1);
    solution_capture_solution_parameter_history = cell(0,1);
end
% These cells keep the exact SQP return candidate and the pre-solve
% checkpoint.  They never take part in the controller decision path.
if options.checkpoint_diagnostics
    checkpoint_sqp_candidate_history = cell(control_steps,1);
    checkpoint_history = cell(control_steps,1);
else
    checkpoint_sqp_candidate_history = cell(0,1);
    checkpoint_history = cell(0,1);
end
warm_start_dual_shift_attempted_history = zeros(control_steps,1);
warm_start_dual_shift_ok_history = zeros(control_steps,1);
warm_start_dual_shift_failed_history = zeros(control_steps,1);
held_history = false(control_steps,1);
held_reason_history = strings(control_steps,1);
held_consecutive_history = false(control_steps,1);
held_run_length_history = zeros(control_steps,1);
unconverged_applied_history = false(control_steps,1);
unconverged_inf_pr_history = nan(control_steps,1);
unconverged_inf_du_history = nan(control_steps,1);
unconverged_run_length_history = zeros(control_steps,1);
residual_gate_accepted_history = false(control_steps,1);
residual_gate_metrics_history = nan(6,control_steps);
% Bookkeeping for the parallel physical acceptance path.
relaxed_accept_history = false(control_steps,1);
relaxed_accept_original_accept_history = false(control_steps,1);
relaxed_accept_relaxed_gate_metrics_history = nan(5,control_steps);
relaxed_accept_relaxed_gate_source_history = strings(control_steps,1);
implicit_root_failed_history = false(control_steps,1);
saturated_history = false(control_steps,1);
command_clipped_history = false(control_steps,1);
inner_component_saturation_fraction = nan(4,control_steps);
% Optional records summarizing the high-rate inner-loop allocation within
% each control interval.
if options.inner_delta_logging
    inner_delta_u_outer = nan(4,control_steps);
    inner_delta_physical_mean = nan(4,control_steps);
    inner_delta_physical_max_abs = nan(4,control_steps);
    inner_delta_u_unsaturated_mean = nan(4,control_steps);
    inner_delta_u_applied_mean = nan(4,control_steps);
    inner_delta_clip_abs_max = nan(4,control_steps);
    inner_delta_clip_signed_max = nan(4,control_steps);
    inner_delta_clip_signed_min = nan(4,control_steps);
    inner_delta_fully_consumed_fraction = nan(4,control_steps);
else
    inner_delta_u_outer = zeros(4,0);
    inner_delta_physical_mean = zeros(4,0);
    inner_delta_physical_max_abs = zeros(4,0);
    inner_delta_u_unsaturated_mean = zeros(4,0);
    inner_delta_u_applied_mean = zeros(4,0);
    inner_delta_clip_abs_max = zeros(4,0);
    inner_delta_clip_signed_max = zeros(4,0);
    inner_delta_clip_signed_min = zeros(4,0);
    inner_delta_fully_consumed_fraction = zeros(4,0);
end
% Optional inner-budget logging.  The active-stage arrays do not alter the
% controller or the result schema.
if options.inner_budget_logging
    inner_budget_active_stage_count = nan(control_steps,1);
    inner_budget_active_fraction = nan(control_steps,1);
else
    inner_budget_active_stage_count = zeros(0,1);
    inner_budget_active_fraction = zeros(0,1);
end
% These arrays keep the raw physical residual gate for the SQP return point
% and, when the recovery solver runs, for the IPOPT return point, together
% with the predicted stage envelopes.
stage_sqp_gate_metrics = nan(6,control_steps);
stage_ipopt_gate_metrics = nan(6,control_steps);
stage_sqp_gate_accepted = false(control_steps,1);
stage_ipopt_gate_accepted = false(control_steps,1);
stage_gate_stage_angle_max_deg = nan(3,control_steps);
stage_gate_stage_omega_max_radps = nan(3,control_steps);
stage_gate_state_box_active_count = nan(2,control_steps);
stage_gate_state_box_total_count = nan(2,control_steps);
stage_gate_stage_state_source = strings(control_steps,1);
soft_rate_max_slack_history = nan(control_steps,1);
soft_rate_sum_slack_history = nan(control_steps,1);
% Optional physical-gate records.  These keep both solver candidates for
% every attempted control step, including one rejected before any recovery
% solver is selected.
physical_sqp_gate_metrics = nan(6,control_steps);
physical_ipopt_gate_metrics = nan(6,control_steps);
physical_sqp_gate_accepted = false(control_steps,1);
physical_ipopt_gate_accepted = false(control_steps,1);
physical_gate_accepted = false(control_steps,1);
physical_gate_source = strings(control_steps,1);
% Optional active-set records.  These arrays are allocated only when the
% logging is switched on and are otherwise empty.
if options.active_set_logging
    active_set_box_lower_stage_count = nan(4,control_steps);
    active_set_box_upper_stage_count = nan(4,control_steps);
    active_set_rate_lower_stage_count = nan(4,control_steps);
    active_set_rate_upper_stage_count = nan(4,control_steps);
    active_set_box_active_total = nan(control_steps,1);
    active_set_rate_active_total = nan(control_steps,1);
    active_set_delta_p_max = nan(control_steps,1);
    active_set_active_detail = cell(control_steps,1);
    active_set_sqp_status = strings(control_steps,1);
    active_set_sqp_iterations = nan(control_steps,1);
    active_set_sqp_inf_pr = nan(control_steps,1);
    active_set_sqp_inf_du = nan(control_steps,1);
    active_set_sqp_qp_status = cell(control_steps,1);
    active_set_ipopt_status = strings(control_steps,1);
    active_set_ipopt_iterations = nan(control_steps,1);
    active_set_ipopt_inf_pr = nan(control_steps,1);
    active_set_ipopt_inf_du = nan(control_steps,1);
    active_set_ipopt_qp_status = cell(control_steps,1);
else
    active_set_box_lower_stage_count = zeros(4,0);
    active_set_box_upper_stage_count = zeros(4,0);
    active_set_rate_lower_stage_count = zeros(4,0);
    active_set_rate_upper_stage_count = zeros(4,0);
    active_set_box_active_total = zeros(0,1);
    active_set_rate_active_total = zeros(0,1);
    active_set_delta_p_max = zeros(0,1);
    active_set_active_detail = cell(0,1);
    active_set_sqp_status = strings(0,1);
    active_set_sqp_iterations = zeros(0,1);
    active_set_sqp_inf_pr = zeros(0,1);
    active_set_sqp_inf_du = zeros(0,1);
    active_set_sqp_qp_status = cell(0,1);
    active_set_ipopt_status = strings(0,1);
    active_set_ipopt_iterations = zeros(0,1);
    active_set_ipopt_inf_pr = zeros(0,1);
    active_set_ipopt_inf_du = zeros(0,1);
    active_set_ipopt_qp_status = cell(0,1);
end
% Optional high-rate plant record.  The default is false, which keeps the
% memory footprint and the output small.
if options.record_raw_plant_state
    raw_plant_capacity = control_steps*plant_steps+1;
    raw_plant_time = nan(1,raw_plant_capacity);
    raw_plant_omega_xyz = nan(3,raw_plant_capacity);
    raw_plant_count = 1;
    raw_plant_time(1) = 0;
    raw_plant_omega_xyz(:,1) = x(10:12);
else
    raw_plant_time = zeros(1,0);
    raw_plant_omega_xyz = zeros(3,0);
    raw_plant_count = 0;
end
state(:,1) = x;
averaged_state(:,1) = x_bar;
if filter_anchor_yaw_unwrap_enabled
    reference_state(:,1) = reference.control_state(:,1);
    reference_state(9,1) = unwrap_yaw_to_branch( ...
        reference_state(9,1),psi_continuous);
    filter_anchor_psi_continuous_history(1) = psi_continuous;
else
    reference_state(:,1) = reference.control_state(:,1);
end
filter_anchor_theta_log_history(1) = filter_theta_log( ...
    state_filter,x_bar);
failure_message = "";
completed_steps = 0;
attempted_steps = 0;
physical_unstable = false;
consecutive_held_triggered = false;
held_fraction_budget_exceeded = false;
position_error_stop_triggered = false;
best_iterate_run_triggered = false;
time = 0;
% Optional boundary that separates control-step BEM calls from the settling
% phase.  The default is false and records nothing.
for control_index = 1:control_steps
    bias = zeros(12,1);
    % The 500-Hz route applies the same sensor model on each 2-ms raw-state
    % sample, so it must not consume an extra 20-Hz noise draw.  The
    % boundary measurement is kept noise-free, for bookkeeping only.
    if enabled.sensor_noise && ~pid_cascade_high_rate_enabled
        bias = nonideal.sensor_sigma(:).*randn(stream,12,1);
    end
    % Keep the averaged yaw on one continuous branch before any consumer
    % sees it.  With the switch off this block is bypassed entirely.
    if filter_anchor_yaw_unwrap_enabled
        if control_index==1
            psi_continuous = x_bar(9);
        else
            psi_continuous = unwrap_yaw_to_branch(x_bar(9),psi_continuous);
        end
        x_bar(9) = psi_continuous;
        filter_anchor_psi_continuous_history(control_index) = psi_continuous;
    end
    % The slow controller and observer see the period-average state.  The
    % raw state remains available to the plant-side inner loop only.
    measurement = x_bar+bias;
    measured_state(:,control_index) = measurement;
    if boundary_record_enabled
        boundary_record_boundary_xbar(:,control_index) = x_bar;
        boundary_record_boundary_measurement(:,control_index) = measurement;
        boundary_record_boundary_reference(:,control_index) = ...
            reference.control_state(:,control_index);
    end
    if options.strict_reference_horizon
        horizon_indices = control_index + (0:control_cfg.predictor.horizon);
        assert(horizon_indices(end) <= size(reference.control_state,2), ...
            'Reference horizon is out of range at control step %d.',control_index);
        horizon_reference = reference.control_state(:,horizon_indices);
    else
        horizon_reference = reference_horizon(reference.control_state, ...
            control_index,control_cfg.predictor.horizon);
    end
    if filter_anchor_yaw_unwrap_enabled
        horizon_reference = unwrap_reference_horizon( ...
            horizon_reference,psi_continuous);
        eta_reference = horizon_reference(7:9,1);
    else
        eta_reference = reference.control_state(7:9,control_index);
    end
    if controller_name=="DOBNMPC"
        w_hat = observer_estimate(z_observer,measurement, ...
            u_observer_previous, ...
            control_cfg,eta_reference);
    else
        w_hat = zeros(6,1);
    end
    if options.checkpoint_diagnostics
        % A complete checkpoint of this control step.  The value copy is
        % deliberate: a later warm-start shift must not mutate what was
        % recorded here.
        checkpoint_history{control_index} = struct( ...
            'x',double(measurement(:)), ...
            'X_reference',double(horizon_reference), ...
            'u_previous',double(u_previous(:)), ...
            'w_hat',double(w_hat(:)), ...
            'warm',warm);
    end
    held_step = false;
    held_reason = "";
    step_exception_text = "";
    try
        % A retained output is not optimal, but its shifted primal horizon
        % is still the next warm sequence.  Keep the optimality flag false
        % while letting that finite horizon feed the following solve.
        initialization = struct('forward_roll_enabled',true, ...
            'use_previous_optimal',has_previous_optimal || ...
                can_retain_last_solution(warm,controller), ...
            'previous_optimal_available',has_previous_optimal, ...
            'warm_sqp_only', ...
                logical(options.warm_sqp_only), ...
            'physical_gate_enabled',options.physical_gate_enabled, ...
            'active_set_logging',options.active_set_logging);
        switch controller_name
            case "DOBNMPC"
                if use_recovery_solver
                    [command,~] = solve_nmpc_step_with_recovery( ...
                        controller,ipopt_controller,measurement, ...
                        horizon_reference,u_previous,w_hat,warm,control_index, ...
                        initialization);
                else
                    command = solve_nmpc_step(controller,measurement, ...
                        horizon_reference,u_previous,w_hat,warm,control_index, ...
                        initialization);
                end
            case "NMPC"
                if use_recovery_solver
                    [command,~] = solve_nmpc_step_with_recovery( ...
                        controller,ipopt_controller,measurement, ...
                        horizon_reference,u_previous,zeros(6,1),warm,control_index, ...
                        initialization);
                else
                    command = solve_nmpc_step(controller,measurement, ...
                        horizon_reference,u_previous,zeros(6,1),warm,control_index, ...
                        initialization);
                end
            case "MPC"
                command = solve_ltv_mpc_step(controller,measurement, ...
                    horizon_reference,u_previous,warm);
            case "PID"
                sample.state = reference.control_state(:,control_index);
                sample.acceleration = ...
                    reference.control_acceleration(:,control_index);
                sample.heading = reference.control_heading(control_index);
                % One call per 50-ms control step, on the same 20-Hz
                % double-notch cycle-average measurement the other
                % controllers use.
                pid_measurement = measurement;
                command = solve_pid_step(controller,pid_measurement,sample, ...
                    pid_state);
                pid_cascade_call_count_history(control_index) = 1;
                pid_state = command.pid_state;
                pid_attitude_error_deg_history(:,control_index) = ...
                    command.attitude_error_deg(:);
                pid_attitude_error_rate_degps_history(:,control_index) = ...
                    command.attitude_error_rate_degps(:);
                pid_rate_error_degps_history(:,control_index) = ...
                    command.rate_error_degps(:);
                pid_torque_command_B_history(:,control_index) = ...
                    command.torque_command_B(:);
                pid_rate_filter_output_radps_history(:,control_index) = ...
                    command.rate_filter_output_radps(:);
                pid_acceleration_command_history(:,control_index) = ...
                    command.acceleration_command(:);
                pid_thrust_specific_history(control_index) = ...
                    command.thrust_specific;
                pid_rotation_error_history(:,control_index) = ...
                    command.rotation_error(:);
                pid_omega_error_history(:,control_index) = ...
                    command.omega_error(:);
        end
    catch exception
        step_exception_text = string(exception.message);
        if contains(string(exception.identifier),"initialGuessInfeasible")
            failure_message = "initial-guess assertion: "+string(exception.message);
            attempted_steps = control_index;
            break;
        end
        if options.held_enabled && ~options.best_iterate_enabled && ...
                any(controller_name==["DOBNMPC","NMPC"]) ...
                && can_retain_last_solution(warm,controller)
            held_step = true;
            held_reason = "exception: "+string(exception.message);
            command = make_retained_solution(warm,controller,struct, ...
                control_index,held_reason);
        else
            failure_message = "controller exception: "+string(exception.message);
            attempted_steps = control_index;
            solver_status_history(control_index) = "exception: "+string(exception.message);
            implicit_root_failed_history(control_index) = ...
                is_implicit_root_failure(solver_status_history(control_index));
            break;
        end
    end
    % Keep the SQP return candidate and the pre-solve checkpoint of this
    % control step.
    if options.checkpoint_diagnostics
        sqp_candidate = command;
        if isfield(command,'sqp_attempt') && isstruct(command.sqp_attempt) && ...
                ~isempty(fieldnames(command.sqp_attempt))
            sqp_candidate = command.sqp_attempt;
        end
        checkpoint_sqp_candidate_history{control_index} = sqp_candidate;
    end
    if options.physical_gate_enabled
        if isfield(command,'sqp_gate_metrics') && ...
                numel(command.sqp_gate_metrics)==6
            physical_sqp_gate_metrics(:,control_index) = ...
                double(command.sqp_gate_metrics(:));
        end
        if isfield(command,'ipopt_gate_metrics') && ...
                numel(command.ipopt_gate_metrics)==6
            physical_ipopt_gate_metrics(:,control_index) = ...
                double(command.ipopt_gate_metrics(:));
        end
        if isfield(command,'sqp_gate_accepted')
            physical_sqp_gate_accepted(control_index) = ...
                logical(command.sqp_gate_accepted);
        end
        if isfield(command,'ipopt_gate_accepted')
            physical_ipopt_gate_accepted(control_index) = ...
                logical(command.ipopt_gate_accepted);
        end
        if isfield(command,'physical_gate_accepted')
            physical_gate_accepted(control_index) = ...
                logical(command.physical_gate_accepted);
        end
        if isfield(command,'physical_gate_source')
            physical_gate_source(control_index) = ...
                string(command.physical_gate_source);
        end
    end
    if options.active_set_logging && controller_name=="DOBNMPC"
        [ss,si,sp,sd,sq,is,ii,ip,id,iq] = ...
            solver_meta(command);
        active_set_sqp_status(control_index)=ss;
        active_set_sqp_iterations(control_index)=si;
        active_set_sqp_inf_pr(control_index)=sp;
        active_set_sqp_inf_du(control_index)=sd;
        active_set_sqp_qp_status{control_index}=sq;
        active_set_ipopt_status(control_index)=is;
        active_set_ipopt_iterations(control_index)=ii;
        active_set_ipopt_inf_pr(control_index)=ip;
        active_set_ipopt_inf_du(control_index)=id;
        active_set_ipopt_qp_status{control_index}=iq;
    end
    if options.inner_budget_logging && ...
            isfield(controller,'inner_budget_enabled') && ...
            logical(controller.inner_budget_enabled) && ...
            isfield(command,'X') && ~isempty(command.X) && ...
            isfield(command,'U') && ~isempty(command.U)
        active_stage_count = 0;
        total_stage_count = controller.Np;
        horizon_state = double(command.X); horizon_input = double(command.U);
        for stage=1:controller.Np
            eta_reference = horizon_reference(7:9,stage);
            eta_stage = horizon_state(7:9,stage);
            omega_stage = horizon_state(10:12,stage);
            omega_command = controller.inner_budget_K_att*(eta_reference-eta_stage);
            tau_stage = -controller.inner_budget_K_omega*(omega_stage-omega_command);
            delta_input = controller.inner_budget_G_pinv*[zeros(1,1);tau_stage];
            applied_proxy = horizon_input(:,stage)+delta_input;
            active_stage_count = active_stage_count + double(any( ...
                (applied_proxy<=controller.inner_budget_lower+1e-6) | ...
                (applied_proxy>=controller.inner_budget_upper-1e-6)));
        end
        inner_budget_active_stage_count(control_index) = active_stage_count;
        inner_budget_active_fraction(control_index) = ...
            active_stage_count/max(1,total_stage_count);
    end
    % Inspect the SQP point the recovery wrapper retained, before the
    % ordinary status gate turns it into a retained solution.  IPOPT returns
    % are never accepted by this parallel path.
    is_nmpc = any(controller_name==["DOBNMPC","NMPC"]);
    relaxed_accept_relaxed_step = false;
    if options.relaxed_accept_enabled && is_nmpc && ~held_step
        [relaxed_candidate,relaxed_metrics,relaxed_source,relaxed_ok] = ...
            evaluate_relaxed_accept(command,controller,u_previous);
        relaxed_accept_relaxed_gate_metrics_history(:,control_index) = ...
            relaxed_metrics(:);
        relaxed_accept_relaxed_gate_source_history(control_index) = relaxed_source;
        if relaxed_ok
            command = relaxed_candidate;
            command.accepted_status = true;
            command.converged = true;
            command.relaxed_accept = true;
            command.solver_used = "sqp-relaxed";
            command.solver_fallback = false;
            command.solver_fallback_reason = "";
            command.held = false;
            relaxed_accept_relaxed_step = true;
            relaxed_accept_history(control_index) = true;
        end
    end
    accepted_status = ~is_nmpc || (isfield(command,'accepted_status') ...
        && logical(command.accepted_status));
    best_iterate_step = isfield(command,'unconverged_applied') && ...
        logical(command.unconverged_applied);
    % An optional acceptance gate, off by default: a finite non-converged
    % primal point counts as accepted only when its raw, unscaled physical
    % residual blocks satisfy the declared gates.
    residual_gate_accepted = false;
    residual_gate_metrics = nan(6,1);
    if options.residual_gate_enabled && best_iterate_step
        [residual_gate_accepted,residual_gate_metrics] = evaluate_residual_gate( ...
            command,controller);
        command.residual_gate_accepted = residual_gate_accepted;
        command.residual_gate_metrics = residual_gate_metrics;
    if residual_gate_accepted
            command.accepted_status = true;
            command.converged = true;
        end
    end
    if accepted_status && ~relaxed_accept_relaxed_step
        relaxed_accept_original_accept_history(control_index) = true;
    end
    if is_nmpc && ~held_step && ~accepted_status && ~best_iterate_step
        if options.held_enabled && ~options.best_iterate_enabled && ...
                can_retain_last_solution(warm,controller)
            held_step = true;
            held_reason = "unacceptable: "+string(command.return_status);
            command = make_retained_solution(warm,controller,command, ...
                control_index,held_reason);
        else
            failure_message = "solver: "+string(command.return_status);
            break;
        end
    end
    attempted_steps = control_index;
    if isfield(command,'max_slack') && isfinite(command.max_slack)
        soft_rate_max_slack_history(control_index) = command.max_slack;
        if isfield(command,'S') && ~isempty(command.S)
            soft_rate_sum_slack_history(control_index) = sum(command.S,'all');
        else
            soft_rate_sum_slack_history(control_index) = 0;
        end
    end
    if options.active_set_logging && controller_name=="DOBNMPC"
        [bl,bu,rl,ru,bt,rt,dpmax,detail] = ...
            active_set_summary(command, u_previous, controller);
        active_set_box_lower_stage_count(:,control_index)=bl;
        active_set_box_upper_stage_count(:,control_index)=bu;
        active_set_rate_lower_stage_count(:,control_index)=rl;
        active_set_rate_upper_stage_count(:,control_index)=ru;
        active_set_box_active_total(control_index)=bt;
        active_set_rate_active_total(control_index)=rt;
        active_set_delta_p_max(control_index)=dpmax;
        active_set_active_detail{control_index}=detail;
    end
    solver_converged(control_index) = command.converged;
    held_history(control_index) = held_step;
    held_reason_history(control_index) = held_reason;
    if isfield(command,'return_status')
        solver_status_history(control_index) = string(command.return_status);
    elseif isfield(command,'solver_stats') && ...
            isfield(command.solver_stats,'return_status')
        solver_status_history(control_index) = ...
            string(command.solver_stats.return_status);
    else
        solver_status_history(control_index) = "unknown";
    end
    if isfield(command,'solver_used')
        solver_used_history(control_index) = string(command.solver_used);
    elseif controller_name=="DOBNMPC" || controller_name=="NMPC"
        solver_used_history(control_index) = string(controller.solver_type);
    else
        solver_used_history(control_index) = controller_name;
    end
    if isfield(command,'solver_fallback')
        solver_fallback_history(control_index) = logical(command.solver_fallback);
    end
    if isfield(command,'solver_fallback_reason')
        solver_fallback_reason_history(control_index) = ...
            string(command.solver_fallback_reason);
    end
    if isfield(command,'sqp_cold_used')
        sqp_cold_used_history(control_index) = logical(command.sqp_cold_used);
    end
    if isfield(command,'sqp_cold_accepted')
        sqp_cold_accepted_history(control_index) = logical(command.sqp_cold_accepted);
    end
    if isfield(command,'sqp_cold_status')
        sqp_cold_status_history(control_index) = string(command.sqp_cold_status);
    end
    if isfield(command,'sqp_cold_iterations')
        sqp_cold_iterations_history(control_index) = double(command.sqp_cold_iterations);
    end
    if isfield(command,'sqp_cold_inf_pr')
        sqp_cold_inf_pr_history(control_index) = double(command.sqp_cold_inf_pr);
    end
    if isfield(command,'sqp_cold_inf_du')
        sqp_cold_inf_du_history(control_index) = double(command.sqp_cold_inf_du);
    end
    if isfield(command,'sqp_cold_objective')
        sqp_cold_objective_history(control_index) = double(command.sqp_cold_objective);
    end
    if isfield(command,'sqp_cold_exception')
        sqp_cold_exception_history(control_index) = string(command.sqp_cold_exception);
    end
    if isfield(command,'exception_text') && ...
            strlength(string(command.exception_text))>0
        step_exception_text = string(command.exception_text);
    elseif isfield(command,'sqp_attempt_exception') && ...
            strlength(string(command.sqp_attempt_exception))>0
        step_exception_text = string(command.sqp_attempt_exception);
    elseif isfield(command,'qp_exception') && ...
            strlength(string(command.qp_exception))>0
        step_exception_text = string(command.qp_exception);
    end
    exception_text_history(control_index) = step_exception_text;
    [qp_count_history(control_index),qp_failure_count_history(control_index), ...
        qp_status_summary_history(control_index), ...
        qp_iteration_summary_history(control_index),qp_records_history{control_index}, ...
        ipopt_status_history(control_index)] = summarize_qp_step_local(command);
    if isfield(command,'warm_start_dual_shift_attempted_count')
        warm_start_dual_shift_attempted_history(control_index) = ...
            double(command.warm_start_dual_shift_attempted_count);
    end
    if isfield(command,'warm_start_dual_shift_ok_count')
        warm_start_dual_shift_ok_history(control_index) = ...
            double(command.warm_start_dual_shift_ok_count);
    end
    if isfield(command,'warm_start_dual_shift_failed_count')
        warm_start_dual_shift_failed_history(control_index) = ...
            double(command.warm_start_dual_shift_failed_count);
    end
    if isfield(command,'solver_inf_pr')
        solver_inf_pr_history(control_index) = command.solver_inf_pr;
        solver_inf_du_history(control_index) = command.solver_inf_du;
    end
    solver_iterations_history(control_index) = ...
        nmpc_iteration_count_history_local(command);
    if isfield(command,'initial_max_rate_constraint_violation')
        initial_guess_rate_violation_history(control_index) = ...
            command.initial_max_rate_constraint_violation;
        initial_guess_box_violation_history(control_index) = ...
            command.initial_max_input_box_violation;
        initial_guess_dynamic_violation_history(control_index) = ...
            command.initial_max_dynamic_equality_violation;
    end
    if isfield(command,'initial_max_inner_budget_violation')
        initial_guess_inner_budget_violation_history(control_index) = ...
            command.initial_max_inner_budget_violation;
    end
    if isfield(command,'initial_guess_source')
        initial_guess_source_history(control_index) = ...
            string(command.initial_guess_source);
    end
    if isfield(command,'cost') && isfinite(double(command.cost))
        solver_objective_history(control_index) = double(command.cost);
    end
    if options.solution_capture_history
        if isfield(command,'decision') && ~isempty(command.decision)
            solution_capture_solution_decision_history{control_index} = ...
                double(command.decision(:));
        end
        if isfield(command,'parameter') && ~isempty(command.parameter)
            solution_capture_solution_parameter_history{control_index} = ...
                double(command.parameter(:));
        end
    end
    if options.stage_gate_residual_logging || options.stage_gate_stage_logging
        [sqp_gate,sqp_ok] = stage_gate_from_output( ...
            command,controller);
        ipopt_gate = nan(6,1); ipopt_ok = false;
        if isfield(command,'solver_used') && ...
                string(command.solver_used)=="ipopt-fallback"
            [ipopt_gate,ipopt_ok] = stage_gate_from_output( ...
                command,controller);
            if isfield(command,'sqp_attempt') && ...
                    ~isempty(command.sqp_attempt)
                [sqp_gate,sqp_ok] = stage_gate_from_output( ...
                    command.sqp_attempt,controller);
            else
                sqp_gate = nan(6,1); sqp_ok = false;
            end
        elseif isfield(command,'solver_used') && ...
                contains(string(command.solver_used),"sqp")
            [sqp_gate,sqp_ok] = stage_gate_from_output( ...
                command,controller);
        end
        stage_sqp_gate_metrics(:,control_index) = sqp_gate;
        stage_ipopt_gate_metrics(:,control_index) = ipopt_gate;
        stage_sqp_gate_accepted(control_index) = sqp_ok;
        stage_ipopt_gate_accepted(control_index) = ipopt_ok;
        stage_output = command;
        if (~isfield(stage_output,'X') || isempty(stage_output.X)) && ...
                isfield(command,'sqp_attempt') && ...
                ~isempty(command.sqp_attempt)
            stage_output = command.sqp_attempt;
        end
        if isfield(stage_output,'X') && ~isempty(stage_output.X)
            Xstage = double(stage_output.X);
            stage_gate_stage_angle_max_deg(:,control_index) = rad2deg(max(abs( ...
                Xstage(7:9,:)),[],2));
            stage_gate_stage_omega_max_radps(:,control_index) = max(abs( ...
                Xstage(10:12,:)),[],2);
            stage_gate_stage_state_source(control_index) = ...
                string(stage_output.solver_used);
            if ~isempty(options.nmpc_state_lower_override)
                lo = options.nmpc_state_lower_override(:);
                hi = options.nmpc_state_upper_override(:);
                tol = 1e-6;
                stage_gate_state_box_active_count(:,control_index) = [ ...
                    sum(abs(Xstage(7,:)-lo(7))<=tol | ...
                        abs(Xstage(7,:)-hi(7))<=tol) + ...
                    sum(abs(Xstage(8,:)-lo(8))<=tol | ...
                        abs(Xstage(8,:)-hi(8))<=tol); ...
                    sum(abs(Xstage(10,:)-lo(10))<=tol | ...
                        abs(Xstage(10,:)-hi(10))<=tol) + ...
                    sum(abs(Xstage(11,:)-lo(11))<=tol | ...
                        abs(Xstage(11,:)-hi(11))<=tol) + ...
                    sum(abs(Xstage(12,:)-lo(12))<=tol | ...
                        abs(Xstage(12,:)-hi(12))<=tol)];
                stage_gate_state_box_total_count(:,control_index) = [ ...
                    2*size(Xstage,2); 3*size(Xstage,2)];
            end
        end
    end
    w_hat_history(:,control_index) = w_hat;
    implicit_root_failed_history(control_index) = is_implicit_root_failure( ...
        solver_status_history(control_index)+" "+held_reason);
    if held_step
        if control_index>1
            held_run_length = held_run_length_history(control_index-1)+1;
        else
            held_run_length = 1;
        end
    else
        held_run_length = 0;
    end
    held_run_length_history(control_index) = held_run_length;
    held_consecutive_history(control_index) = held_run_length>1;
    unconverged_applied_history(control_index) = best_iterate_step;
    residual_gate_accepted_history(control_index) = residual_gate_accepted;
    residual_gate_metrics_history(:,control_index) = residual_gate_metrics;
    if best_iterate_step
        if control_index>1
            unconverged_run_length = unconverged_run_length_history(control_index-1)+1;
        else
            unconverged_run_length = 1;
        end
        unconverged_inf_pr_history(control_index) = command.solver_inf_pr;
        unconverged_inf_du_history(control_index) = command.solver_inf_du;
    else
        unconverged_run_length = 0;
    end
    unconverged_run_length_history(control_index) = unconverged_run_length;
    if best_iterate_step && options.stop_on_best_iterate_run && ...
            unconverged_run_length>=options.max_best_iterate_run
        best_iterate_run_triggered = true;
        failure_message = "best-iterate run reached "+ ...
            string(options.max_best_iterate_run)+" steps at control step "+ ...
            string(control_index);
    end
    if held_consecutive_history(control_index) && ...
            options.stop_on_consecutive_held
        consecutive_held_triggered = true;
        failure_message = "Consecutive held at control steps "+ ...
            string(control_index-1)+" and "+string(control_index);
        break;
    end
    if held_step && options.stop_on_max_consecutive_held && ...
            held_run_length>options.max_consecutive_held
        consecutive_held_triggered = true;
        failure_message = "held run exceeded "+ ...
            string(options.max_consecutive_held)+" steps at control step "+ ...
            string(control_index);
        break;
    end
    if held_step && options.stop_on_held_fraction_excess && ...
            sum(held_history(1:control_index))/held_fraction_denominator( ...
            options,control_index,control_steps,completed_steps) ...
            > options.max_held_fraction
        held_fraction_budget_exceeded = true;
        failure_message = "held fraction exceeded "+ ...
            string(100*options.max_held_fraction)+" percent at control step "+ ...
            string(control_index);
        break;
    end
    if ~command.converged && ~held_step && ~best_iterate_step
        if isfield(command,'solver_stats')
            failure_message = "solver: "+string(command.solver_stats.return_status);
        elseif isfield(command,'solver_output') ...
                && isfield(command.solver_output,'message')
            failure_message = "solver: "+string(command.solver_output.message);
        else
            failure_message = "controller did not converge";
        end
        break;
    end
    if is_nmpc || controller_name=="MPC"
        if held_step
            % Keep the shifted primal horizon that make_retained_solution
            % produced for the next warm start.  It is not an optimal
            % solution, so the optimality flag stays false and the stale
            % duals are discarded.
            warm = command;
            warm.lam_x = [];
            warm.lam_g = [];
            has_previous_optimal = false;
        else
            warm = command;
            has_previous_optimal = isfield(command,'accepted_status') && ...
                logical(command.accepted_status) && ...
                isfield(command,'converged') && logical(command.converged);
        end
    end
    u = command.u_applied;
    input_raw(:,control_index) = command.u_raw;
    input_applied(:,control_index) = u;
    [at_boundary,command_clipped] = input_saturation_status( ...
        command.u_raw,u,controller_cfg.input.lower,controller_cfg.input.upper);
    if isfield(command,'saturated')
        at_boundary = at_boundary || logical(command.saturated);
    end
    saturated_history(control_index) = at_boundary;
    command_clipped_history(control_index) = command_clipped;
    predictor_wrench_B(:,control_index) = predictor_wrench( ...
        control_cfg,u,"nmpc_prediction");
    wrench_sum = zeros(6,1);
    total_wrench_sum = zeros(6,1);
    added_mass_sum = zeros(6,1);
    applied_sum = zeros(4,1);
    inner_tau_sum = zeros(3,1);
    inner_tau_peak_abs_step = zeros(3,1);
    inner_tau_peak_signed_step = zeros(3,1);
    inner_omega_command_sum = zeros(3,1);
    inner_saturated_count = 0;
    inner_component_saturated_count = zeros(4,1);
    inner_delta_sum = zeros(4,1);
    inner_delta_abs_max = zeros(4,1);
    inner_delta_unsaturated_sum = zeros(4,1);
    inner_delta_applied_sum = zeros(4,1);
    inner_delta_clip_abs_max_step = zeros(4,1);
    inner_delta_clip_signed_max_step = -inf(4,1);
    inner_delta_clip_signed_min_step = inf(4,1);
    inner_delta_valid_count = zeros(4,1);
    inner_delta_fully_consumed_count = zeros(4,1);
    rate_feedback_omega_sum = zeros(3,1);
    % T1'b: retain every actually applied high-rate input and the adjacent
    % filtered states, then evaluate the exact Gamma6 values in one batch.
    % The observer integration remains pointwise; only the expensive lookup
    % call is batched, so no window-mean approximation is introduced.
    observer_applied_block = nan(4,plant_steps);
    observer_xbar_block = nan(12,plant_steps+1);
    try
        for plant_index = 1:plant_steps
            if pid_cascade_high_rate_enabled && plant_index>1 && ...
                    mod(plant_index-1,pid_cascade_plant_group)==0
                % Update every four 0.5-ms plant samples (2 ms) from the
                % instantaneous raw plant state.  The PID Butterworth
                % filters are discretized at this same dt through
                % solve_pid_step's dt_override path; no extra filter or
                % period-average state is introduced here.
                pid_measurement = measure_state(x,nonideal,stream);
                command = solve_pid_step(controller,pid_measurement,sample, ...
                    pid_state,pid_cascade_dt_s,nan(3,1));
                pid_cascade_call_count_history(control_index) = ...
                    pid_cascade_call_count_history(control_index)+1;
                pid_state = command.pid_state;
                u = command.u_applied;
                pid_attitude_error_deg_history(:,control_index) = ...
                    command.attitude_error_deg(:);
                pid_attitude_error_rate_degps_history(:,control_index) = ...
                    command.attitude_error_rate_degps(:);
                pid_rate_error_degps_history(:,control_index) = ...
                    command.rate_error_degps(:);
                pid_torque_command_B_history(:,control_index) = ...
                    command.torque_command_B(:);
                pid_rate_filter_output_radps_history(:,control_index) = ...
                    command.rate_filter_output_radps(:);
                pid_high_rate_update_count = pid_high_rate_update_count+1;
                assert(pid_high_rate_update_count<=pid_high_rate_capacity, ...
                    'The PID update history is full.');
                pid_high_rate_state_history(:,pid_high_rate_update_count) = x(1:12);
                pid_high_rate_measurement_history(:,pid_high_rate_update_count) = pid_measurement;
                pid_high_rate_time_history(pid_high_rate_update_count) = time;
                pid_high_rate_u_raw_history(:,pid_high_rate_update_count) = command.u_raw(:);
                pid_high_rate_u_applied_history(:,pid_high_rate_update_count) = command.u_applied(:);
                pid_high_rate_control_step_history(pid_high_rate_update_count) = control_index;
            end
            x_bar_start = x_bar;
            observer_xbar_block(:,plant_index) = x_bar_start;
            omega_rate_feedback = x(10:12);
            if rate_feedback_filter_enabled
                [omega_rate_feedback,rate_feedback_filter_state] = ...
                    rate_feedback_filter_step(omega_rate_feedback, ...
                    rate_feedback_filter_state);
            end
            eta_feedback = x(7:9);
            if attitude_feedback_filter_enabled
                [eta_feedback,attitude_feedback_filter_state] = ...
                    attitude_feedback_filter_step(eta_feedback, ...
                    attitude_feedback_filter_state);
                attitude_feedback_count = attitude_feedback_count+1;
                attitude_feedback_raw_eta(:,attitude_feedback_count) = x(7:9);
                attitude_feedback_filtered_eta(:,attitude_feedback_count) = ...
                    eta_feedback;
            end
            if filter_anchor_yaw_unwrap_enabled
                eta_feedback(3) = unwrap_yaw_to_branch( ...
                    eta_feedback(3),eta_reference(3));
            end
            if ~first_inner_input_captured
                first_inner_u_outer = double(u(:));
                first_inner_eta_measured = double(eta_feedback(:));
                first_inner_omega_rate_feedback = double(omega_rate_feedback(:));
                first_inner_eta_reference = double(eta_reference(:));
                first_inner_input_captured = true;
            end
            % Every outer controller, PID included, drives the same physical
            % 0.5-ms attitude and rate inner loop.  The PID command is its
            % outer-loop input; there is no bypass.
            inner_output = attitude_inner_command( ...
                u,eta_feedback,omega_rate_feedback,eta_reference,inner);
            if options.inner_delta_logging
                delta_physical_step = double(inner_output.delta_physical(:));
                u_unsaturated_step = double(inner_output.u_unsaturated(:));
                u_applied_step = double(inner_output.u_applied(:));
                clip_step = u_unsaturated_step-u_applied_step;
                inner_delta_sum = inner_delta_sum+delta_physical_step;
                inner_delta_abs_max = max(inner_delta_abs_max, ...
                    abs(delta_physical_step));
                inner_delta_unsaturated_sum = ...
                    inner_delta_unsaturated_sum+u_unsaturated_step;
                inner_delta_applied_sum = inner_delta_applied_sum+u_applied_step;
                inner_delta_clip_abs_max_step = max( ...
                    inner_delta_clip_abs_max_step,abs(clip_step));
                inner_delta_clip_signed_max_step = max( ...
                    inner_delta_clip_signed_max_step,clip_step);
                inner_delta_clip_signed_min_step = min( ...
                    inner_delta_clip_signed_min_step,clip_step);
                delta_valid = abs(delta_physical_step)>1e-12;
                inner_delta_valid_count = ...
                    inner_delta_valid_count+double(delta_valid);
                inner_delta_fully_consumed_count = ...
                    inner_delta_fully_consumed_count+double( ...
                    delta_valid & abs(u_applied_step-u) < ...
                    0.01*abs(delta_physical_step));
            end
            % The numerical added-mass derivative is backward-differenced
            % from the preceding 0.5-ms plant sample.  Pass the saved
            % pre-update state first, and only then overwrite it with the
            % current pre-plant state.  The first sample has an empty
            % previous state and therefore exactly zero added-mass wrench.
            nonideal_step = nonideal;
            if isfield(nonideal,'added_mass_enabled') && ...
                    logical(nonideal.added_mass_enabled)
                nonideal_step.added_mass_previous_state = added_mass_previous_x;
                added_mass_previous_x_this_step = x;
            else
                added_mass_previous_x_this_step = zeros(0,1);
            end
            if boundary_record_enabled
                boundary_record_count = boundary_record_count+1;
                m2i = boundary_record_count;
                boundary_record_time(m2i) = time;
                boundary_record_control_step(m2i) = control_index;
                boundary_record_plant_index(m2i) = plant_index;
                boundary_record_phase(:,m2i) = x(13:14);
                boundary_record_x(:,m2i) = x(1:12);
                boundary_record_R(:,:,m2i) = rotation_body_to_global(x(7:9));
                boundary_record_u_outer(:,m2i) = u;
                boundary_record_delta_physical(:,m2i) = ...
                    inner_output.delta_physical(:);
                boundary_record_u_unsaturated(:,m2i) = ...
                    inner_output.u_unsaturated(:);
                boundary_record_u_applied(:,m2i) = ...
                    inner_output.u_applied(:);
                boundary_record_attitude_error(:,m2i) = ...
                    inner_output.attitude_error(:);
                boundary_record_omega_command_B(:,m2i) = ...
                    inner_output.omega_command_B(:);
                boundary_record_tau_inner_B(:,m2i) = ...
                    inner_output.tau_inner_B(:);
                boundary_record_v_B(:,m2i) = ...
                    boundary_record_R(:,:,m2i)'*x(4:6);
                % This read-only RHS evaluation supplies the instantaneous
                % pre-RK4 aero wrench for the boundary record; it does not
                % feed the plant or any controller state.
                [~,boundary_record_diagnostic] = plant_rhs(time,x,inner_output.u_applied, ...
                    plant_cfg,nonideal_step);
                boundary_record_aero_wrench_B(:,m2i) = ...
                    boundary_record_diagnostic.aero_wrench_B(:);
            end
            [x,wrench,total_wrench,added_mass_wrench] = plant_rk4_step( ...
                time,x,inner_output.u_applied,plant_cfg,nonideal_step);
            if isfield(nonideal,'added_mass_enabled') && ...
                    logical(nonideal.added_mass_enabled)
                added_mass_previous_x = added_mass_previous_x_this_step;
            end
            if boundary_record_enabled
                boundary_record_x_next(:,m2i) = x(1:12);
            end
            if options.record_raw_plant_state
                raw_plant_count = raw_plant_count+1;
                raw_plant_time(raw_plant_count) = time+h;
                raw_plant_omega_xyz(:,raw_plant_count) = x(10:12);
            end
            filter_input = u(1:2);
            if pid_cascade_enabled
                filter_input = inner_output.u_applied(1:2);
            end
            [state_filter,x_bar] = update_wingbeat_state_filter( ...
                state_filter,x,filter_input);
            if filter_anchor_reanchor_enabled
                [state_filter,x_bar,reanchor_event] = ...
                    refresh_filter_anchor(plant_cfg,state_filter, ...
                    x_bar,control_index,time,filter_anchor_reanchor_settings, ...
                    controller_name);
                if ~isempty(reanchor_event)
                    filter_anchor_reanchor_events(end+1,1) = reanchor_event; %#ok<AGROW>
                    filter_anchor_reanchor_continuity_history(control_index) = ...
                        reanchor_event.continuity_residual_rad;
                end
            end
            if filter_anchor_yaw_unwrap_enabled
                psi_continuous = unwrap_yaw_to_branch(x_bar(9),psi_continuous);
                x_bar(9) = psi_continuous;
            end
            observer_applied_block(:,plant_index) = inner_output.u_applied;
            time = time+h;
            wrench_sum = wrench_sum+wrench;
            total_wrench_sum = total_wrench_sum+total_wrench;
            added_mass_sum = added_mass_sum+added_mass_wrench;
            applied_sum = applied_sum+inner_output.u_applied;
            inner_tau_sum = inner_tau_sum+inner_output.tau_inner_B;
            tau_inner_step = double(inner_output.tau_inner_B(:));
            tau_inner_abs = abs(tau_inner_step);
            peak_mask = tau_inner_abs>inner_tau_peak_abs_step;
            inner_tau_peak_abs_step = max(inner_tau_peak_abs_step,tau_inner_abs);
            inner_tau_peak_signed_step(peak_mask) = tau_inner_step(peak_mask);
            rate_feedback_omega_sum = rate_feedback_omega_sum+ ...
                omega_rate_feedback;
            inner_omega_command_sum = inner_omega_command_sum+ ...
                inner_output.omega_command_B;
            inner_saturated_count = inner_saturated_count+ ...
                double(inner_output.saturated);
            inner_component_saturated_count = ...
                inner_component_saturated_count+double( ...
                abs(inner_output.u_applied-inner_output.u_unsaturated)>1e-12);
        end
        observer_xbar_block(:,plant_steps+1) = x_bar;
        if controller_name=="DOBNMPC"
            if lower(string(control_cfg.predictor.model_type))=="gamma6"
                observer_wrench_block = predictor_wrench_batch( ...
                    control_cfg,observer_applied_block,"observer");
            else
                % Gamma_ref is an analytic ablation model rather than a
                % Gamma6 LUT; retain its original pointwise evaluation.
                observer_wrench_block = zeros(6,plant_steps);
                for observer_index = 1:plant_steps
                    observer_wrench_block(:,observer_index) = predictor_wrench( ...
                        control_cfg,observer_applied_block(:,observer_index), ...
                        "observer");
                end
            end
            for observer_index = 1:plant_steps
                z_observer = observer_slow_rk4_step(z_observer, ...
                    observer_xbar_block(:,observer_index)+bias, ...
                    observer_xbar_block(:,observer_index+1)+bias, ...
                    observer_applied_block(:,observer_index), ...
                    control_cfg,eta_reference, ...
                    observer_wrench_block(:,observer_index));
            end
        end
    catch exception
        failure_message = "plant exception: "+string(exception.message);
        break;
    end
    completed_steps = control_index;
    state(:,control_index+1) = x;
    averaged_state(:,control_index+1) = x_bar;
    if filter_anchor_yaw_unwrap_enabled
        filter_anchor_psi_continuous_history(control_index+1) = psi_continuous;
    end
    filter_anchor_theta_log_history(control_index+1) = ...
        filter_theta_log(state_filter,x_bar);
    if boundary_record_enabled
        boundary_record_boundary_xbar(:,control_index+1) = x_bar;
    end
    if filter_anchor_yaw_unwrap_enabled
        next_reference_index = min(2,size(horizon_reference,2));
        reference_state(:,control_index+1) = ...
            horizon_reference(:,next_reference_index);
    else
        reference_state(:,control_index+1) = ...
            reference.control_state(:,control_index+1);
    end
    plant_mean_wrench_B(:,control_index) = wrench_sum/plant_steps;
    plant_mean_total_wrench_B(:,control_index) = ...
        total_wrench_sum/plant_steps;
    added_mass_mean_wrench_B(:,control_index) = added_mass_sum/plant_steps;
    input_plant_mean(:,control_index) = applied_sum/plant_steps;
    u_observer_previous = input_plant_mean(:,control_index);
    observer_nominal_input(:,control_index) = u_observer_previous;
    try
        observer_nominal_wrench_B(:,control_index) = predictor_wrench( ...
            control_cfg,u_observer_previous,"observer");
    catch exception
        % Preserve the solved control interval and all first-step quantities
        % when a diagnostic Gamma6 domain assertion is raised while forming
        % the observer nominal term.  No value is clamped or substituted;
        % the run is terminated and the original exception is recorded.
        failure_message = "observer nominal wrench exception: "+ ...
            string(exception.message);
        attempted_steps = control_index;
        break;
    end
    inner_torque_B(:,control_index) = inner_tau_sum/plant_steps;
    inner_torque_peak_abs_B(:,control_index) = inner_tau_peak_abs_step;
    inner_torque_peak_signed_B(:,control_index) = inner_tau_peak_signed_step;
    inner_omega_command_B(:,control_index) = ...
        inner_omega_command_sum/plant_steps;
    rate_feedback_omega_B(:,control_index) = ...
        rate_feedback_omega_sum/plant_steps;
    inner_saturation_fraction(control_index) = ...
        inner_saturated_count/plant_steps;
    inner_component_saturation_fraction(:,control_index) = ...
        inner_component_saturated_count/plant_steps;
    if options.inner_delta_logging
        inner_delta_u_outer(:,control_index) = u;
        inner_delta_physical_mean(:,control_index) = ...
            inner_delta_sum/plant_steps;
        inner_delta_physical_max_abs(:,control_index) = ...
            inner_delta_abs_max;
        inner_delta_u_unsaturated_mean(:,control_index) = ...
            inner_delta_unsaturated_sum/plant_steps;
        inner_delta_u_applied_mean(:,control_index) = ...
            inner_delta_applied_sum/plant_steps;
        inner_delta_clip_abs_max(:,control_index) = ...
            inner_delta_clip_abs_max_step;
        inner_delta_clip_signed_max(:,control_index) = ...
            inner_delta_clip_signed_max_step;
        inner_delta_clip_signed_min(:,control_index) = ...
            inner_delta_clip_signed_min_step;
        inner_delta_fully_consumed_fraction(:,control_index) = ...
            inner_delta_fully_consumed_count ./ ...
            max(1,inner_delta_valid_count);
    end
    if controller_name=="DOBNMPC"
        w_hat = observer_estimate(z_observer,x_bar, ...
            u_observer_previous,control_cfg, ...
            eta_reference);
    else
        w_hat = zeros(6,1);
    end
    u_previous = u;
    position_error_now = norm(x(1:3)-reference.control_state(1:3,control_index+1));
    if options.stop_on_position_error && position_error_now>options.max_position_error_m
        position_error_stop_triggered = true;
        failure_message = "position error exceeded "+ ...
            string(options.max_position_error_m)+" m at control step "+ ...
            string(control_index);
        break;
    end
    if norm(x(1:3)-reference.control_state(1:3,control_index+1))>100 ...
            || norm(x(4:6))>100 || norm(x(10:12))>500
        failure_message = "instability threshold exceeded";
        physical_unstable = true;
        break;
    end
    if best_iterate_run_triggered
        break;
    end
end

valid_control = 1:completed_steps;
valid_log = 1:attempted_steps;
valid_state = 1:completed_steps+1;
result.scenario = char(scenario);
result.controller = char(controller_name);
result.predictor_model = char(options.predictor_model);
result.random_seed = random_seed;
result.initialization_injection_enabled = initialization_injection.enabled;
result.initialization_injection_path = char(initialization_injection.path);
result.initialization_injection_initial_field_names = ...
    initialization_injection.initial_field_names;
result.initialization_injection_settling_series_field_names = ...
    initialization_injection.settling_series_field_names;
result.initialization_injection_injected_fields = ...
    initialization_injection.injected_field_names;
result.initialization_injection_not_injected_fields = ...
    initialization_injection.not_injected_field_names;
result.initial_state_before_settling = x_before_settling;
result.settling = settling;
result.settling_time_s = settling.duration_s;
result.settling_state = settling.state;
result.settling_last_period_state = settling.last_period_state;
result.settling_phase_rad = settling.state(13:14);
result.initial_average_window_first_sample = settling.last_period_state(1:12,1);
result.initial_average_window_last_sample = settling.last_period_state(1:12,end);
result.initial_notch_state = settling.rate_feedback_filter_state;
result.initial_attitude_feedback_filter_state = attitude_feedback_filter_state;
result.initial_observer_z = z_observer;
result.initial_rate_feedback_filter_state_used = ...
    initial_rate_feedback_filter_state_used;
result.initial_attitude_feedback_filter_state_used = ...
    initial_attitude_feedback_filter_state_used;
result.initial_observer_z_used = initial_observer_z_used;
result.first_inner_u_outer = first_inner_u_outer;
result.first_inner_eta_measured = first_inner_eta_measured;
result.first_inner_omega_rate_feedback = first_inner_omega_rate_feedback;
result.first_inner_eta_reference = first_inner_eta_reference;
result.first_inner_K_att = double(inner.K_att);
result.first_inner_K_omega = double(inner.K_omega);
result.enabled = enabled;
result.gust_window_s = options.gust_window_s;
result.completed_steps = completed_steps;
result.attempted_control_steps = attempted_steps;
result.required_steps = control_steps;
result.failure_message = failure_message;
result.completed = completed_steps>=control_steps;
result.physical_unstable = physical_unstable;
result.solver_failed = startsWith(lower(failure_message),"solver:") ...
    || startsWith(lower(failure_message),"controller exception:");
result.plant_failed = startsWith(lower(failure_message),"plant exception:");
result.unstable = physical_unstable;
result.time = (0:completed_steps)*Ts;
result.state = state(:,valid_state);
result.averaged_state = averaged_state(:,valid_state);
result.reference_state = reference_state(:,valid_state);
result.measured_state = measured_state(:,valid_control);
result.input_raw = input_raw(:,valid_control);
result.input_applied = input_applied(:,valid_control);
result.pid_cascade_enabled = pid_cascade_enabled;
result.pid_cascade_high_rate_enabled = pid_cascade_high_rate_enabled;
result.pid_rebuild_enabled = pid_rebuild_enabled;
result.pid_rebuild_structure = 'position -> attitude -> torque';
result.pid_rebuild_state_source = '20-Hz double-notch cycle-average state';
result.pid_cascade_dt_s = pid_cascade_dt_s;
result.pid_cascade_plant_group = pid_cascade_plant_group;
result.pid_cascade_state_update_dt_s = pid_cascade_dt_s;
result.pid_attitude_derivative_dt_s = pid_cascade_dt_s;
result.pid_cascade_substeps_per_control = ...
    double(pid_cascade_high_rate_enabled)*pid_cascade_substeps + ...
    double(~pid_cascade_high_rate_enabled);
result.pid_cascade_call_count = pid_cascade_call_count_history(valid_control);
result.pid_cascade_dt_history = pid_cascade_dt_history(valid_control);
if pid_cascade_high_rate_enabled
    keep_pid_high = 1:pid_high_rate_update_count;
    result.pid_high_rate_state_history = ...
        pid_high_rate_state_history(:,keep_pid_high);
    result.pid_high_rate_measurement_history = ...
        pid_high_rate_measurement_history(:,keep_pid_high);
    result.pid_high_rate_time_history = ...
        pid_high_rate_time_history(keep_pid_high);
    result.pid_high_rate_u_raw_history = ...
        pid_high_rate_u_raw_history(:,keep_pid_high);
    result.pid_high_rate_u_applied_history = ...
        pid_high_rate_u_applied_history(:,keep_pid_high);
    result.pid_high_rate_control_step_history = ...
        pid_high_rate_control_step_history(keep_pid_high);
else
    result.pid_high_rate_state_history = zeros(12,0);
    result.pid_high_rate_measurement_history = zeros(12,0);
    result.pid_high_rate_time_history = zeros(1,0);
    result.pid_high_rate_u_raw_history = zeros(4,0);
    result.pid_high_rate_u_applied_history = zeros(4,0);
    result.pid_high_rate_control_step_history = zeros(1,0);
end
result.pid_attitude_error_deg = ...
    pid_attitude_error_deg_history(:,valid_control);
result.pid_attitude_error_rate_degps = ...
    pid_attitude_error_rate_degps_history(:,valid_control);
result.pid_rate_error_degps = ...
    pid_rate_error_degps_history(:,valid_control);
result.pid_torque_command_B = ...
    pid_torque_command_B_history(:,valid_control);
result.pid_rate_filter_output_radps = ...
    pid_rate_filter_output_radps_history(:,valid_control);
result.pid_acceleration_command = ...
    pid_acceleration_command_history(:,valid_control);
result.pid_thrust_specific = ...
    pid_thrust_specific_history(valid_control);
result.pid_rotation_error = ...
    pid_rotation_error_history(:,valid_control);
result.pid_omega_error = ...
    pid_omega_error_history(:,valid_control);
result.input_plant_mean = input_plant_mean(:,valid_control);
result.plant_mean_wrench_B = plant_mean_wrench_B(:,valid_control);
result.plant_mean_total_wrench_B = ...
    plant_mean_total_wrench_B(:,valid_control);
result.added_mass_mean_wrench_B = ...
    added_mass_mean_wrench_B(:,valid_control);
result.predictor_wrench_B = predictor_wrench_B(:,valid_control);
result.observer_nominal_input = ...
    observer_nominal_input(:,valid_control);
result.observer_nominal_wrench_B = ...
    observer_nominal_wrench_B(:,valid_control);
result.w_hat = w_hat_history(:,valid_control);
result.w_hat_attempted = w_hat_history(:,valid_log);
result.inner_torque_B = inner_torque_B(:,valid_control);
result.inner_torque_peak_abs_B = inner_torque_peak_abs_B(:,valid_control);
result.inner_torque_peak_signed_B = inner_torque_peak_signed_B(:,valid_control);
result.inner_omega_command_B = ...
    inner_omega_command_B(:,valid_control);
result.rate_feedback_omega_B = rate_feedback_omega_B(:,valid_control);
result.inner_saturation_fraction = ...
    inner_saturation_fraction(valid_control);
result.inner_component_saturation_fraction = ...
    inner_component_saturation_fraction(:,valid_control);
if options.inner_delta_logging
    result.inner_delta_logging = true;
    result.inner_delta_u_outer = inner_delta_u_outer(:,1:attempted_steps);
    result.inner_delta_physical_mean = ...
        inner_delta_physical_mean(:,1:attempted_steps);
    result.inner_delta_physical_max_abs = ...
        inner_delta_physical_max_abs(:,1:attempted_steps);
    result.inner_delta_u_unsaturated_mean = ...
        inner_delta_u_unsaturated_mean(:,1:attempted_steps);
    result.inner_delta_u_applied_mean = ...
        inner_delta_u_applied_mean(:,1:attempted_steps);
    result.inner_delta_clip_abs_max = ...
        inner_delta_clip_abs_max(:,1:attempted_steps);
    result.inner_delta_clip_signed_max = ...
        inner_delta_clip_signed_max(:,1:attempted_steps);
    result.inner_delta_clip_signed_min = ...
        inner_delta_clip_signed_min(:,1:attempted_steps);
    result.inner_delta_fully_consumed_fraction = ...
        inner_delta_fully_consumed_fraction(:,1:attempted_steps);
else
result.inner_delta_logging = false;
end
if boundary_record_enabled
    keep_boundary_record = 1:boundary_record_count;
    result.boundary_record = struct( ...
        'enabled',true, ...
        'count',boundary_record_count, ...
        'time_s',boundary_record_time(keep_boundary_record), ...
        'control_step',boundary_record_control_step(keep_boundary_record), ...
        'plant_index',boundary_record_plant_index(keep_boundary_record), ...
        'phase_rad',boundary_record_phase(:,keep_boundary_record), ...
        'x',boundary_record_x(:,keep_boundary_record), ...
        'x_next',boundary_record_x_next(:,keep_boundary_record), ...
        'R_B_to_G',boundary_record_R(:,:,keep_boundary_record), ...
        'u_outer',boundary_record_u_outer(:,keep_boundary_record), ...
        'delta_physical',boundary_record_delta_physical(:,keep_boundary_record), ...
        'u_unsaturated',boundary_record_u_unsaturated(:,keep_boundary_record), ...
        'u_applied',boundary_record_u_applied(:,keep_boundary_record), ...
        'attitude_error',boundary_record_attitude_error(:,keep_boundary_record), ...
        'omega_command_B',boundary_record_omega_command_B(:,keep_boundary_record), ...
        'tau_inner_B',boundary_record_tau_inner_B(:,keep_boundary_record), ...
        'aero_wrench_B',boundary_record_aero_wrench_B(:,keep_boundary_record), ...
        'v_B',boundary_record_v_B(:,keep_boundary_record), ...
        'boundary_xbar',boundary_record_boundary_xbar(:,1:completed_steps+1), ...
        'boundary_measurement',boundary_record_boundary_measurement(:,1:attempted_steps), ...
        'boundary_reference',boundary_record_boundary_reference(:,1:attempted_steps));
else
    result.boundary_record = struct('enabled',false,'count',0);
end
if options.inner_budget_logging
    result.inner_budget_logging = true;
    result.inner_budget_active_stage_count = ...
        inner_budget_active_stage_count(1:attempted_steps);
    result.inner_budget_active_fraction = ...
        inner_budget_active_fraction(1:attempted_steps);
else
    result.inner_budget_logging = false;
end
result.inner_K_att = inner.K_att;
result.inner_K_omega = inner.K_omega;
result.predictor_K_att = control_cfg.predictor.K_att;
result.predictor_K_omega = control_cfg.predictor.K_omega;
result.predictor_horizon = control_cfg.predictor.horizon;
result.predictor_discrete_substeps = control_cfg.predictor.discrete_substeps;
result.inner_budget_mode = char(inner_budget_mode_selected);
if isfield(controller,'n_decision')
    result.nmpc_decision_variables = controller.n_decision;
    result.nmpc_constraint_rows = numel(controller.lbg);
    result.nmpc_dynamic_constraint_rows = controller.n_dynamic_constraints;
    result.nmpc_rate_constraint_rows = controller.n_rate_constraints;
    if isfield(controller,'n_inner_budget_constraints')
        result.nmpc_inner_budget_constraint_rows = controller.n_inner_budget_constraints;
    else
        result.nmpc_inner_budget_constraint_rows = 0;
    end
else
    result.nmpc_decision_variables = NaN;
    result.nmpc_constraint_rows = NaN;
    result.nmpc_dynamic_constraint_rows = NaN;
    result.nmpc_rate_constraint_rows = NaN;
    result.nmpc_inner_budget_constraint_rows = NaN;
end
result.rate_feedback_filter_mode = char(options.rate_feedback_filter_mode);
result.rate_feedback_filter_enabled = rate_feedback_filter_enabled;
result.rate_feedback_filter_center_Hz = options.rate_feedback_filter_center_Hz;
result.rate_feedback_filter_Q = options.rate_feedback_filter_Q;
result.rate_feedback_filter_cutoff_Hz = options.rate_feedback_filter_cutoff_Hz;
result.attitude_feedback_filter_mode = ...
    char(options.attitude_feedback_filter_mode);
result.attitude_feedback_filter_enabled = attitude_feedback_filter_enabled;
result.attitude_feedback_filter_centres_Hz = ...
    options.attitude_feedback_filter_centres_Hz;
result.attitude_feedback_filter_Q = options.attitude_feedback_filter_Q;
result.attitude_feedback_filter_axes = options.attitude_feedback_filter_axes;
result.attitude_feedback_filter_state = attitude_feedback_filter_state;
if attitude_feedback_filter_enabled
    result.attitude_feedback_raw_eta = ...
        attitude_feedback_raw_eta(:,1:attitude_feedback_count);
    result.attitude_feedback_filtered_eta = ...
        attitude_feedback_filtered_eta(:,1:attitude_feedback_count);
    result.attitude_feedback_time = ...
        (0:attitude_feedback_count-1)*h;
else
    result.attitude_feedback_raw_eta = zeros(3,0);
    result.attitude_feedback_filtered_eta = zeros(3,0);
    result.attitude_feedback_time = zeros(1,0);
end
if options.record_raw_plant_state
    result.raw_plant_time = raw_plant_time(1:raw_plant_count);
    result.raw_plant_omega_xyz = raw_plant_omega_xyz(:,1:raw_plant_count);
else
    result.raw_plant_time = zeros(1,0);
    result.raw_plant_omega_xyz = zeros(3,0);
end
result.record_raw_plant_state = options.record_raw_plant_state;
result.raw_plant_sample_time_s = h;
result.outer_state_filter_mode = state_filter.mode;
result.outer_state_filter_window_samples = ...
    plant_cfg.outer_state_average.window_samples;
result.filter_anchor_yaw_unwrap_enabled = filter_anchor_yaw_unwrap_enabled;
result.filter_anchor_reanchor_enabled = filter_anchor_reanchor_enabled;
result.filter_anchor_reanchor_settings = filter_anchor_reanchor_settings;
result.filter_anchor_reanchor_events = filter_anchor_reanchor_events;
result.filter_anchor_reanchor_count = numel(filter_anchor_reanchor_events);
result.filter_anchor_reanchor_continuity_history = ...
    filter_anchor_reanchor_continuity_history(1:completed_steps);
continuity_values = result.filter_anchor_reanchor_continuity_history( ...
    isfinite(result.filter_anchor_reanchor_continuity_history));
if isempty(continuity_values)
    result.filter_anchor_reanchor_continuity_max_rad = NaN;
    result.filter_anchor_reanchor_continuity_exceed_count = 0;
    result.filter_anchor_reanchor_continuity_sample_count = 0;
    result.filter_anchor_reanchor_continuity_exceed_fraction = 0;
    result.filter_anchor_reanchor_continuity_exceed_steps = zeros(1,0);
else
    result.filter_anchor_reanchor_continuity_max_rad = max(continuity_values);
    exceed_mask = continuity_values >= filter_anchor_reanchor_settings.continuity_tol_rad;
    result.filter_anchor_reanchor_continuity_exceed_count = sum(exceed_mask);
    result.filter_anchor_reanchor_continuity_sample_count = numel(continuity_values);
    result.filter_anchor_reanchor_continuity_exceed_fraction = ...
        sum(exceed_mask)/numel(continuity_values);
    result.filter_anchor_reanchor_continuity_exceed_steps = find( ...
        isfinite(result.filter_anchor_reanchor_continuity_history) & ...
        result.filter_anchor_reanchor_continuity_history >= ...
        filter_anchor_reanchor_settings.continuity_tol_rad);
end
result.filter_anchor_psi_continuous_history = ...
    filter_anchor_psi_continuous_history(1:completed_steps+1);
result.filter_anchor_theta_log_history = ...
    filter_anchor_theta_log_history(1:completed_steps+1);
result.added_mass_enabled = nonideal.added_mass_enabled;
result.input_rate_enabled = options.input_rate_enabled;
result.input_rate_du_max = options.input_rate_du_max;
result.lambda_torque = control_cfg.observer.lambda_torque;
result.held_enabled = options.held_enabled;
result.stop_on_consecutive_held = options.stop_on_consecutive_held;
result.stop_on_max_consecutive_held = options.stop_on_max_consecutive_held;
result.max_held_fraction = options.max_held_fraction;
result.held_fraction_use_completed_steps = options.held_fraction_use_completed_steps;
result.consecutive_held_triggered = consecutive_held_triggered;
result.best_iterate_run_triggered = best_iterate_run_triggered;
result.held_fraction_budget_exceeded = held_fraction_budget_exceeded;
result.position_error_stop_triggered = position_error_stop_triggered;
result.stop_on_position_error = options.stop_on_position_error;
result.max_position_error_m = options.max_position_error_m;
result.max_consecutive_held_allowed = options.max_consecutive_held;
result.held = held_history(valid_log);
result.held_reason = held_reason_history(valid_log);
result.held_consecutive = held_consecutive_history(valid_log);
result.held_run_length = held_run_length_history(valid_log);
result.held_steps = find(held_history(valid_log));
result.held_count = sum(held_history(valid_log));
result.held_fraction = result.held_count/max(1,control_steps);
result.held_fraction_completed = result.held_count/max(1,completed_steps);
if isempty(valid_log)
    result.max_consecutive_held = 0;
else
result.max_consecutive_held = max(held_run_length_history(valid_log));
end
result.best_iterate_enabled = options.best_iterate_enabled;
result.stop_on_best_iterate_run = options.stop_on_best_iterate_run;
result.max_best_iterate_run = options.max_best_iterate_run;
result.unconverged_applied = unconverged_applied_history(valid_log);
result.unconverged_applied_steps = find(result.unconverged_applied);
result.unconverged_applied_count = sum(result.unconverged_applied);
result.unconverged_applied_fraction = result.unconverged_applied_count/max(1,control_steps);
result.unconverged_inf_pr = unconverged_inf_pr_history(valid_log);
result.unconverged_inf_du = unconverged_inf_du_history(valid_log);
result.unconverged_run_length = unconverged_run_length_history(valid_log);
result.residual_gate_enabled = options.residual_gate_enabled;
result.residual_gate_accepted = residual_gate_accepted_history(valid_log);
result.residual_gate_accepted_steps = find(result.residual_gate_accepted);
result.residual_gate_accepted_count = sum(result.residual_gate_accepted);
result.residual_gate_accepted_fraction = result.residual_gate_accepted_count/max(1,control_steps);
result.residual_gate_metrics = residual_gate_metrics_history(:,valid_log);
result.relaxed_accept_enabled = options.relaxed_accept_enabled;
result.relaxed_accept = relaxed_accept_history(valid_log);
result.relaxed_accept_steps = find(result.relaxed_accept);
result.relaxed_accept_count = sum(result.relaxed_accept);
result.relaxed_accept_fraction = ...
    result.relaxed_accept_count/max(1,control_steps);
result.relaxed_accept_original_accept = relaxed_accept_original_accept_history(valid_log);
result.relaxed_accept_relaxed_gate_metrics = ...
    relaxed_accept_relaxed_gate_metrics_history(:,valid_log);
result.relaxed_gate_source = ...
    relaxed_accept_relaxed_gate_source_history(valid_log);
result.stage_sqp_gate_metrics = stage_sqp_gate_metrics(:,valid_log);
result.stage_ipopt_gate_metrics = stage_ipopt_gate_metrics(:,valid_log);
result.stage_sqp_gate_accepted = stage_sqp_gate_accepted(valid_log);
result.stage_ipopt_gate_accepted = stage_ipopt_gate_accepted(valid_log);
result.stage_gate_stage_angle_max_deg = stage_gate_stage_angle_max_deg(:,valid_log);
result.stage_gate_stage_omega_max_radps = ...
    stage_gate_stage_omega_max_radps(:,valid_log);
result.stage_gate_state_box_active_count = ...
    stage_gate_state_box_active_count(:,valid_log);
result.stage_gate_state_box_total_count = ...
    stage_gate_state_box_total_count(:,valid_log);
result.stage_gate_stage_state_source = stage_gate_stage_state_source(valid_log);
result.physical_gate_enabled = options.physical_gate_enabled;
result.physical_sqp_gate_metrics = physical_sqp_gate_metrics(:,valid_log);
result.physical_ipopt_gate_metrics = physical_ipopt_gate_metrics(:,valid_log);
result.physical_sqp_gate_accepted = physical_sqp_gate_accepted(valid_log);
result.physical_ipopt_gate_accepted = physical_ipopt_gate_accepted(valid_log);
result.physical_gate_accepted = ...
    physical_gate_accepted(valid_log);
result.physical_gate_source = ...
    physical_gate_source(valid_log);
result.physical_gate_thresholds = [1e-3;1e-3;1e-3;1e-2;1e-6;1e-6];
if options.active_set_logging
    result.active_set_logging = true;
    result.active_set_box_lower_stage_count = ...
        active_set_box_lower_stage_count(:,1:attempted_steps);
    result.active_set_box_upper_stage_count = ...
        active_set_box_upper_stage_count(:,1:attempted_steps);
    result.active_set_rate_lower_stage_count = ...
        active_set_rate_lower_stage_count(:,1:attempted_steps);
    result.active_set_rate_upper_stage_count = ...
        active_set_rate_upper_stage_count(:,1:attempted_steps);
    result.active_set_box_active_total = ...
        active_set_box_active_total(1:attempted_steps);
    result.active_set_rate_active_total = ...
        active_set_rate_active_total(1:attempted_steps);
    result.active_set_delta_p_max = active_set_delta_p_max(1:attempted_steps);
    result.active_set_active_detail = active_set_active_detail(1:attempted_steps);
    result.active_set_sqp_status = active_set_sqp_status(1:attempted_steps);
    result.active_set_sqp_iterations = active_set_sqp_iterations(1:attempted_steps);
    result.active_set_sqp_inf_pr = active_set_sqp_inf_pr(1:attempted_steps);
    result.active_set_sqp_inf_du = active_set_sqp_inf_du(1:attempted_steps);
    result.active_set_sqp_qp_status = active_set_sqp_qp_status(1:attempted_steps);
    result.active_set_ipopt_status = active_set_ipopt_status(1:attempted_steps);
    result.active_set_ipopt_iterations = active_set_ipopt_iterations(1:attempted_steps);
    result.active_set_ipopt_inf_pr = active_set_ipopt_inf_pr(1:attempted_steps);
    result.active_set_ipopt_inf_du = active_set_ipopt_inf_du(1:attempted_steps);
    result.active_set_ipopt_qp_status = active_set_ipopt_qp_status(1:attempted_steps);
else
result.active_set_logging = false;
end
result.input_rate_soft_enabled = logical(options.input_rate_soft_enabled);
result.input_rate_soft_rho = options.input_rate_soft_rho;
result.soft_rate_max_slack = soft_rate_max_slack_history(1:attempted_steps);
result.soft_rate_sum_slack = soft_rate_sum_slack_history(1:attempted_steps);
if options.physical_gate_enabled && strlength(options.physical_gate_log_path)>0
    z1_steps = (1:attempted_steps)';
    z1_table = table(z1_steps, ...
        physical_sqp_gate_metrics(1,1:attempted_steps)', ...
        physical_sqp_gate_metrics(2,1:attempted_steps)', ...
        physical_sqp_gate_metrics(3,1:attempted_steps)', ...
        physical_sqp_gate_metrics(4,1:attempted_steps)', ...
        physical_sqp_gate_metrics(5,1:attempted_steps)', ...
        physical_sqp_gate_metrics(6,1:attempted_steps)', ...
        physical_sqp_gate_accepted(1:attempted_steps), ...
        physical_ipopt_gate_metrics(1,1:attempted_steps)', ...
        physical_ipopt_gate_metrics(2,1:attempted_steps)', ...
        physical_ipopt_gate_metrics(3,1:attempted_steps)', ...
        physical_ipopt_gate_metrics(4,1:attempted_steps)', ...
        physical_ipopt_gate_metrics(5,1:attempted_steps)', ...
        physical_ipopt_gate_metrics(6,1:attempted_steps)', ...
        physical_ipopt_gate_accepted(1:attempted_steps), ...
        physical_gate_accepted(1:attempted_steps), ...
        physical_gate_source(1:attempted_steps), ...
        'VariableNames',{'control_step', ...
        'sqp_position','sqp_velocity','sqp_attitude','sqp_omega', ...
        'sqp_rate','sqp_input_box','sqp_gate_accepted', ...
        'ipopt_position','ipopt_velocity','ipopt_attitude','ipopt_omega', ...
        'ipopt_rate','ipopt_input_box','ipopt_gate_accepted', ...
        'physical_gate_accepted','physical_gate_source'});
    candidate_directory = fileparts(char(options.physical_gate_log_path));
    if ~isempty(candidate_directory) && ~isfolder(candidate_directory)
        mkdir(candidate_directory);
    end
    writetable(z1_table,char(options.physical_gate_log_path));
    result.physical_gate_log_path = char(options.physical_gate_log_path);
else
    result.physical_gate_log_path = '';
end
if isempty(valid_log)
    result.max_consecutive_unconverged = 0;
else
    result.max_consecutive_unconverged = max(unconverged_run_length_history(valid_log));
end
result.nonheld_solver_convergence_failures = sum( ...
    ~solver_converged(valid_log) & ~held_history(valid_log));
result.solver_fallback_enabled = use_recovery_solver;
result.sqp_max_iter = options.sqp_max_iter;
result.ipopt_fallback_max_iter = options.ipopt_fallback_max_iter;
result.qp_config = options.qp_config;
% Where the controller object came from.  These fields record the cache
% outcome and do not affect control.
result.controller_cache_enabled = controller_cache_enabled;
result.controller_cache_key = char(options.controller_cache_key);
result.controller_cache_hit = controller_cache_hit;
% Diagnostic provenance only: expose the controller's effective SQP Hessian
% setting.  This does not alter the NLP or any solver calculation.
if isfield(controller,'qp_hessian_type')
    result.qp_hessian_type = char(controller.qp_hessian_type);
else
    result.qp_hessian_type = 'exact (sqpmethod default)';
end
if isfield(controller,'qp_solver')
    result.qp_solver = char(controller.qp_solver);
else
    result.qp_solver = '';
end
if isfield(controller,'constraint_row_scale_mode')
    result.constraint_row_scale_mode = controller.constraint_row_scale_mode;
    result.constraint_row_scale = controller.constraint_row_scale;
else
    result.constraint_row_scale_mode = char(options.constraint_row_scale_mode);
    result.constraint_row_scale = [];
end
result.Q_Delta_override = options.Q_Delta_override;
if isfield(controller,'P') && isfield(controller,'predictor') && ...
        any(controller_name==["DOBNMPC","NMPC"])
    result.terminal_weight_P = controller.P;
    result.terminal_kappa = controller.terminal_kappa;
    result.terminal_dare_P = controller.P/max(controller.terminal_kappa,eps);
    result.terminal_dare_Q = controller.cfg.cost.Q;
    result.terminal_dare_R = controller.cfg.cost.R;
    result.terminal_dare_Rd = controller.cfg.cost.Rd;
    if isfield(controller.cfg.cost,'dare_R_override') && ...
            ~isempty(controller.cfg.cost.dare_R_override)
        result.terminal_dare_R_used = controller.cfg.cost.dare_R_override;
    else
        result.terminal_dare_R_used = controller.cfg.cost.R;
    end
    try
        x_zero = zeros(12,1); u_trim = controller.cfg.input.trim;
        w_zero = zeros(6,1); eta_zero = zeros(3,1);
        A_c = full(controller.predictor.A(x_zero,u_trim,w_zero,eta_zero));
        B_c = full(controller.predictor.B(x_zero,u_trim,w_zero,eta_zero));
        Tsd = controller.cfg.predictor.sample_time;
        left_dare = eye(12)-Tsd*A_c/2;
        A_d = left_dare\(eye(12)+Tsd*A_c/2);
        B_d = left_dare\(Tsd*B_c);
        Sx = controller.cfg.cost.Sx; Su = controller.cfg.cost.Su;
        A_s = Sx\(A_d*Sx); B_s = Sx\(B_d*Su);
        P_dare = result.terminal_dare_P;
        R_used = result.terminal_dare_R_used;
        K_s = -(R_used+B_s'*P_dare*B_s)\(B_s'*P_dare*A_s);
        result.terminal_dare_A = A_s;
        result.terminal_dare_B = B_s;
        result.terminal_dare_K = K_s;
        result.terminal_dare_rho = max(abs(eig(A_s+B_s*K_s)));
        result.terminal_dare_residual = A_s'*P_dare*A_s-P_dare ...
            -A_s'*P_dare*B_s*((R_used+B_s'*P_dare*B_s)\(B_s'*P_dare*A_s)) ...
            +controller.cfg.cost.Q;
        result.terminal_dare_residual_norm = norm(result.terminal_dare_residual,'fro');
    catch dare_exception
        result.terminal_dare_error = string(dare_exception.message);
    end
end
result.initial_guess_rate_violation = ...
    initial_guess_rate_violation_history(valid_log);
result.initial_guess_box_violation = ...
    initial_guess_box_violation_history(valid_log);
result.initial_guess_dynamic_violation = ...
    initial_guess_dynamic_violation_history(valid_log);
result.initial_guess_inner_budget_violation = ...
    initial_guess_inner_budget_violation_history(valid_log);
result.initial_guess_source = initial_guess_source_history(valid_log);
result.candidate_selection = false;
result.solver_converged = solver_converged(valid_log);
result.solver_status = solver_status_history(valid_log);
result.solver_used = solver_used_history(valid_log);
result.solver_fallback = solver_fallback_history(valid_log);
result.solver_fallback_reason = ...
    solver_fallback_reason_history(valid_log);
result.gamma6_domain_monitor = gamma6_domain_monitor('snapshot');
result.solver_inf_pr = solver_inf_pr_history(valid_log);
result.solver_inf_du = solver_inf_du_history(valid_log);
result.solver_iterations = solver_iterations_history(valid_log);
result.solver_objective = solver_objective_history(valid_log);
result.sqp_cold_used = sqp_cold_used_history(valid_log);
result.sqp_cold_accepted = sqp_cold_accepted_history(valid_log);
result.sqp_cold_status = sqp_cold_status_history(valid_log);
result.sqp_cold_iterations = sqp_cold_iterations_history(valid_log);
result.sqp_cold_inf_pr = sqp_cold_inf_pr_history(valid_log);
result.sqp_cold_inf_du = sqp_cold_inf_du_history(valid_log);
result.sqp_cold_objective = sqp_cold_objective_history(valid_log);
result.sqp_cold_exception = sqp_cold_exception_history(valid_log);
result.exception_text = exception_text_history(valid_log);
result.qp_count = qp_count_history(valid_log);
result.qp_failure_count = qp_failure_count_history(valid_log);
result.qp_status_summary = qp_status_summary_history(valid_log);
result.qp_iteration_summary = qp_iteration_summary_history(valid_log);
result.qp_records = qp_records_history(valid_log);
result.ipopt_status = ipopt_status_history(valid_log);
if options.checkpoint_diagnostics && options.warm_cold_compare_enabled
    result.warm_cold_compare = run_warm_cold_compare_local( ...
        scenario,controller,checkpoint_history, ...
        solver_fallback_history,held_history,attempted_steps);
else
    result.warm_cold_compare = struct;
end
if options.solution_capture_history
    result.solution_capture_history = true;
    result.solution_capture_solution_decision_history = ...
        solution_capture_solution_decision_history(valid_log);
    result.solution_capture_solution_parameter_history = ...
        solution_capture_solution_parameter_history(valid_log);
else
    result.solution_capture_history = false;
end
if options.checkpoint_diagnostics
    result.checkpoint_diagnostics = true;
    result.checkpoint_sqp_candidate_history = ...
        checkpoint_sqp_candidate_history(valid_log);
    result.checkpoint_history = ...
        checkpoint_history(valid_log);
else
    result.checkpoint_diagnostics = false;
end
result.warm_start_dual_shift_attempted = ...
    warm_start_dual_shift_attempted_history(valid_log);
result.warm_start_dual_shift_ok = ...
    warm_start_dual_shift_ok_history(valid_log);
result.warm_start_dual_shift_failed = ...
    warm_start_dual_shift_failed_history(valid_log);
result.warm_start_dual_shift_attempted_count = ...
    sum(result.warm_start_dual_shift_attempted);
result.warm_start_dual_shift_ok_count = ...
    sum(result.warm_start_dual_shift_ok);
result.warm_start_dual_shift_failed_count = ...
    sum(result.warm_start_dual_shift_failed);
result.saturated = saturated_history(valid_control);
result.command_clipped = command_clipped_history(valid_control);
result.input_lower = controller_cfg.input.lower;
result.input_upper = controller_cfg.input.upper;
result.mechanism_input_lower = plant_cfg.input.lower;
result.mechanism_input_upper = plant_cfg.input.upper;
result.nmpc_frequency_margin_enabled = uses_nmpc_frequency_margin;
result.nmpc_frequency_lower_Hz = options.nmpc_frequency_lower_Hz;
result.nmpc_frequency_upper_Hz = options.nmpc_frequency_upper_Hz;
result.implicit_trapezoid_root_failed = ...
    implicit_root_failed_history(valid_log);
result.implicit_trapezoid_root_failed_count = ...
    sum(result.implicit_trapezoid_root_failed);
result.control_log = make_control_log( ...
    valid_log,Ts,valid_control,solver_used_history,solver_status_history, ...
    solver_converged,solver_fallback_history,solver_fallback_reason_history, ...
    solver_inf_pr_history,solver_inf_du_history,solver_iterations_history, ...
    solver_objective_history,exception_text_history,qp_count_history, ...
    qp_failure_count_history,qp_status_summary_history, ...
    qp_iteration_summary_history,ipopt_status_history,held_history, ...
    held_consecutive_history,held_run_length_history,held_reason_history, ...
    implicit_root_failed_history,unconverged_applied_history, ...
    unconverged_run_length_history,unconverged_inf_pr_history, ...
    unconverged_inf_du_history,initial_guess_source_history, ...
    initial_guess_rate_violation_history,initial_guess_box_violation_history, ...
    initial_guess_dynamic_violation_history, ...
    sqp_cold_used_history,sqp_cold_accepted_history,sqp_cold_status_history, ...
    sqp_cold_iterations_history,sqp_cold_inf_pr_history,sqp_cold_inf_du_history, ...
    sqp_cold_objective_history,sqp_cold_exception_history, ...
    relaxed_accept_original_accept_history,relaxed_accept_history, ...
    relaxed_accept_relaxed_gate_source_history);
result = add_run_diagnostics(result);
result.metrics = tracking_metrics(result,scenario,root);
if options.save_result
    results_directory = char(options.output_directory);
    if ~isfolder(results_directory)
        mkdir(results_directory);
    end
    label = options.run_label;
    if label~=""
        label = "_"+label;
    end
    output_path = fullfile(results_directory, ...
        scenario+"_"+controller_name+label+".mat");
    control_log_path = fullfile(results_directory, ...
        scenario+"_"+controller_name+label+"_control_log.csv");
    writetable(result.control_log,control_log_path);
    result.output_path = output_path;
    result.control_log_path = control_log_path;
    save(output_path,'result','-v7');
end
fprintf('\nTRACKING RUN %s / %s\n',scenario,controller_name);
fprintf('completed=%d/%d unstable=%d position RMSE=%.12g m', ...
    completed_steps,control_steps,result.unstable,result.metrics.position_rmse_m);
if failure_message~=""
    fprintf(' failure=%s',failure_message);
end
fprintf('\n');
end

function error_deg = pid_attitude_error_deg_local(x,reference_state,heading_reference)
%PID_ATTITUDE_ERROR_DEG_LOCAL Boundary attitude error in PID axis order.
% Keep this mapping identical to solve_pid_step: state Euler components are
% [phi theta psi] at indices [7 8 9], while the PID axis order is [x y z]
% = [pitch roll yaw].  The wrapped error is evaluated only at the 20-Hz
% boundary and is then held over the 2-ms cascade substeps.
x = double(x(:));
reference_state = double(reference_state(:));
eta_xyz = [x(8);x(7);x(9)];
eta_reference_xyz = [reference_state(8);reference_state(7);heading_reference];
error_deg = rad2deg(mod(eta_reference_xyz-eta_xyz+pi,2*pi)-pi);
end

function enabled = complete_enabled(input)
names = {'periodic_airflow','step_gust','sensor_noise','param_mismatch'};
for index = 1:numel(names)
    if isfield(input,names{index})
        enabled.(names{index}) = logical(input.(names{index}));
    else
        enabled.(names{index}) = false;
    end
end
end

function injection = load_initialization_injection_local(path)
%LOAD_INITIALIZATION_INJECTION_LOCAL Restore a complete saved initial state.
% An empty path is the default and performs no file I/O.  Rather than a
% hand-written subset, every top-level initial_* field, the whole settling
% struct and every settling_* field is copied into the injection record.
% The aliases below exist for the runtime call sites.
injection = struct('enabled',false,'path',"",'random_seed',NaN, ...
    'initial_state_before_settling',zeros(14,1), ...
    'settling',struct,'settling_state',zeros(14,1), ...
    'state',zeros(14,1),'settling_last_period_state',zeros(14,152), ...
    'settling_phase_rad',zeros(2,1), ...
    'initial_average_window_first_sample',zeros(12,1), ...
    'initial_average_window_last_sample',zeros(12,1), ...
    'initial_notch_state',struct,'initial_attitude_feedback_filter_state',struct, ...
    'initial_observer_z',zeros(6,1), ...
    'initial_fields',struct,'settling_series_fields',struct, ...
    'initial_field_names',{{}},'settling_series_field_names',{{}}, ...
    'injected_field_names',{{}},'not_injected_field_names',{{}});
path = string(path);
if strlength(path)==0
    return
end
assert(isfile(path),'Initialization injection MAT is missing: %s',path);
loaded = load(path);
if isfield(loaded,'result')
    saved = loaded.result;
else
    saved = loaded;
end
assert(isstruct(saved),'Initialization injection source must contain a struct.');
saved_names = fieldnames(saved);
initial_names = saved_names(startsWith(saved_names,'initial_'));
settling_series_names = saved_names(startsWith(saved_names,'settling_'));
required = {'state','settling_state','settling','settling_last_period_state', ...
    'settling_phase_rad','initial_state_before_settling', ...
    'initial_average_window_first_sample','initial_average_window_last_sample', ...
    'initial_notch_state','initial_attitude_feedback_filter_state', ...
    'initial_observer_z','random_seed'};
for k = 1:numel(required)
    assert(isfield(saved,required{k}), ...
        'Initialization injection MAT lacks required field %s.',required{k});
end
assert(isstruct(saved.settling) && isfield(saved.settling,'state') && ...
    isfield(saved.settling,'last_period_state'), ...
    'Injected settling struct lacks state/history fields.');
injection.enabled = true;
injection.path = path;
% Whole-file restore of the initial-condition namespaces.  These loops are
% intentionally data-driven so a newly added initial field cannot be
% silently omitted by the injection path.
injection.initial_field_names = initial_names(:);
injection.settling_series_field_names = settling_series_names(:);
injection.injected_field_names = ...
    [{'random_seed';'settling'};initial_names(:);settling_series_names(:)];
injection.not_injected_field_names = cell(0,1);
for k = 1:numel(initial_names)
    name = initial_names{k};
    value = saved.(name);
    injection.initial_fields.(name) = value;
    injection.(name) = value;
end
injection.settling = saved.settling;
for k = 1:numel(settling_series_names)
    name = settling_series_names{k};
    value = saved.(name);
    injection.settling_series_fields.(name) = value;
    injection.(name) = value;
end
injection.random_seed = double(saved.random_seed);
assert(isscalar(injection.random_seed) && isfinite(injection.random_seed) && ...
    injection.random_seed==round(injection.random_seed), ...
    'Injected random_seed must be a finite integer scalar.');
injection.initial_state_before_settling = double( ...
    saved.initial_state_before_settling(:));
injection.settling = saved.settling;
injection.settling_state = double(saved.settling_state(:));
injection.state = double(saved.state(:,1));
injection.settling_last_period_state = double( ...
    saved.settling_last_period_state);
injection.settling_phase_rad = double(saved.settling_phase_rad(:));
injection.initial_average_window_first_sample = double( ...
    saved.initial_average_window_first_sample(:));
injection.initial_average_window_last_sample = double( ...
    saved.initial_average_window_last_sample(:));
injection.initial_notch_state = saved.initial_notch_state;
injection.initial_attitude_feedback_filter_state = ...
    saved.initial_attitude_feedback_filter_state;
injection.initial_observer_z = double(saved.initial_observer_z(:));
assert(numel(injection.initial_state_before_settling)==14 && ...
    numel(injection.settling_state)==14 && numel(injection.state)==14 && ...
    isequal(size(injection.settling_last_period_state),[14 152]) && ...
    numel(injection.settling_phase_rad)==2 && ...
    numel(injection.initial_average_window_first_sample)==12 && ...
    numel(injection.initial_average_window_last_sample)==12 && ...
    numel(injection.initial_observer_z)==6, ...
    'Injected initialization dimensions do not match schema.');
assert(all(isfinite(injection.initial_state_before_settling)) && ...
    all(isfinite(injection.settling_state)) && all(isfinite(injection.state)) && ...
    all(isfinite(injection.settling_last_period_state(:))) && ...
    all(isfinite(injection.settling_phase_rad)) && ...
    all(isfinite(injection.initial_average_window_first_sample)) && ...
    all(isfinite(injection.initial_average_window_last_sample)) && ...
    all(isfinite(injection.initial_observer_z)), ...
    'Injected initialization contains non-finite values.');
assert(max(abs(injection.state-injection.settling_state))==0 && ...
    max(abs(injection.settling.state(:)-injection.settling_state(:)))==0 && ...
    max(abs(injection.settling.last_period_state(:)- ...
    injection.settling_last_period_state(:)))==0 && ...
    max(abs(injection.settling_phase_rad- ...
    injection.settling_state(13:14)))==0, ...
    'Injected state/settling fields are inconsistent.');
assert(max(abs(injection.initial_average_window_first_sample- ...
    injection.settling_last_period_state(1:12,1)))==0 && ...
    max(abs(injection.initial_average_window_last_sample- ...
    injection.settling_last_period_state(1:12,end)))==0, ...
    'Injected average-window endpoint fields are inconsistent.');
end

function options = option_defaults(options)
defaults.lut_path = "";
defaults.duration_s = NaN;
defaults.control_steps_override = NaN;
defaults.enabled = struct;
defaults.gust_window_s = [inf,inf];
defaults.predictor_model = "Gamma6";
defaults.gamma_ref_fit = struct;
defaults.random_seed = NaN;
% Optional initialization injection for an exact rerun.  An empty path
% keeps the settling-based initialization below.
defaults.initialization_injection_path = "";
defaults.initial_state_perturbation = zeros(14,1);
defaults.save_result = true;
defaults.run_label = "";
defaults.output_directory = "";
defaults.domain_log_path = "";
defaults.reference_override = struct;
defaults.strict_reference_horizon = false;
defaults.pid_override = struct;
% Optional 500-Hz PID cascade.  The default is the 20-Hz path.
defaults.pid_cascade_high_rate_enabled = false;
defaults.nonideal_override = struct;
defaults.added_mass_enabled = false;
defaults.predictor_horizon = NaN;
defaults.predictor_substeps_override = NaN;
defaults.nmpc_state_lower_override = [];
defaults.nmpc_state_upper_override = [];
defaults.nmpc_input_lower_override = [];
defaults.nmpc_input_upper_override = [];
defaults.inner_as_input_enabled = false;
defaults.smooth_saturation_enabled = false;
defaults.inner_as_input_reserve_margin_enabled = false;
defaults.inner_as_input_reserve_margin_m = 0;
defaults.constraint_row_scale_mode = "inherit";
defaults.K_eta_override = [];
defaults.K_omega_override = [];
defaults.rate_feedback_filter_mode = "none";
defaults.rate_feedback_filter_center_Hz = NaN;
defaults.rate_feedback_filter_Q = NaN;
defaults.rate_feedback_filter_cutoff_Hz = NaN;
defaults.attitude_feedback_filter_mode = "none";
defaults.attitude_feedback_filter_centres_Hz = ...
    [13.1396393044225;2*13.1396393044225];
defaults.attitude_feedback_filter_Q = 1;
defaults.attitude_feedback_filter_axes = [true;true;true];
defaults.outer_state_filter_mode = "rectangular";
% Two independent switches, both on by default.
defaults.filter_anchor_yaw_unwrap = struct('enabled',true);
defaults.filter_anchor_reanchor = struct('enabled',true, ...
    'threshold_rad',pi/2,'continuity_tol_rad',1e-3);
defaults.input_rate_enabled = false;
defaults.input_rate_du_max = inf(4,1);
defaults.input_rate_soft_enabled = false;
defaults.input_rate_soft_rho = 1e4;
defaults.lambda_tau_override = NaN;
defaults.Q_Delta_override = [];
defaults.relaxed_attitude_enabled = true;
defaults.nmpc_frequency_margin_enabled = false;
defaults.nmpc_frequency_lower_Hz = 1.53;
defaults.nmpc_frequency_upper_Hz = 17.48;
defaults.held_enabled = true;
defaults.stop_on_consecutive_held = false;
defaults.stop_on_max_consecutive_held = true;
defaults.stop_on_held_fraction_excess = false;
defaults.max_held_fraction = 0.10;
defaults.held_fraction_use_completed_steps = false;
defaults.stop_on_position_error = true;
defaults.max_position_error_m = 1.0;
% A run of retained steps this long stops the run.  A short run of them is
% ordinary; a long one means the solver is no longer keeping up.
defaults.max_consecutive_held = 20;
defaults.solver_fallback_enabled = true;
% The SQP tries briefly and hands an unaccepted step to the recovery
% solver, which is given room to finish it.
defaults.sqp_max_iter = 50;
% Controller graph reuse.  These switches are off by default, so every
% call constructs its own controller.
defaults.controller_cache_enabled = false;
defaults.controller_cache_key = "";
defaults.controller_cache_reset = false;
% After the first, un-warmed solve, use only the first warm SQP attempt and
% turn an unacceptable result into a retained solution.
defaults.warm_sqp_only = false;
% Recovery-solver budget.  An unresolved recovery is turned into a logged
% retained solution beyond this bound.
defaults.ipopt_fallback_max_iter = 3000;
% Optional input-increment penalty override; empty leaves the configured
% penalty in place.
defaults.best_iterate_enabled = false;
defaults.stop_on_best_iterate_run = false;
defaults.max_best_iterate_run = 20;
defaults.residual_gate_enabled = false;
defaults.record_raw_plant_state = false;
defaults.qp_config = struct('solver','qrqp','silent_output',true);
defaults.nlp_callback_enabled = false;
defaults.nlp_callback_directory = "";
defaults.stage_gate_residual_logging = false;
defaults.stage_gate_stage_logging = false;
defaults.physical_gate_enabled = false;
defaults.physical_gate_log_path = "";
% Parallel acceptance path.  It is a call-site policy only and does not
% change the nmpc_status_accepted helper.
defaults.relaxed_accept_enabled = true;
defaults.active_set_logging = false;
defaults.inner_delta_logging = false;
defaults.inner_budget_logging = false;
defaults.inner_budget_mode = "";
defaults.solution_capture_history = false;
defaults.checkpoint_diagnostics = false;
defaults.warm_cold_compare_enabled = false;
defaults.candidate_selection_enabled = false;
defaults.boundary_record_enabled = false;
defaults.velocity_torque = struct('enabled',false,'model',"linear", ...
    'D_tau',zeros(3,3),'E_tau',zeros(3,3));
% JIT compiling the CasADi graphs speeds up the predictor and leaves its
% results alone, but it needs a C compiler on the path, so it is off unless
% asked for.
defaults.casadi_codegen_jit = false;
% A name that is not an option is almost always a misspelling, and filling in
% the default for the option that was meant would let the run finish with a
% setting the caller believes is in force.  Name the field and stop.
unknown = setdiff(fieldnames(options),fieldnames(defaults));
if ~isempty(unknown)
    error('run_tracking_simulation:UnknownOption', ...
        'Not an option: %s.',strjoin(cellstr(string(unknown)),', '));
end
names = fieldnames(defaults);
for index = 1:numel(names)
    if ~isfield(options,names{index})
        options.(names{index}) = defaults.(names{index});
    end
end
options.lut_path = string(options.lut_path);
options.predictor_model = string(options.predictor_model);
options.run_label = string(options.run_label);
options.output_directory = string(options.output_directory);
options.domain_log_path = string(options.domain_log_path);
options.initialization_injection_path = string( ...
    options.initialization_injection_path);
options.nlp_callback_enabled = logical(options.nlp_callback_enabled);
options.stage_gate_residual_logging = logical(options.stage_gate_residual_logging);
options.stage_gate_stage_logging = logical(options.stage_gate_stage_logging);
options.physical_gate_enabled = logical(options.physical_gate_enabled);
options.physical_gate_log_path = string(options.physical_gate_log_path);
options.relaxed_accept_enabled = logical(options.relaxed_accept_enabled);
options.active_set_logging = logical(options.active_set_logging);
options.inner_delta_logging = logical( ...
    options.inner_delta_logging);
options.inner_budget_logging = logical( ...
    options.inner_budget_logging);
options.checkpoint_diagnostics = logical(options.checkpoint_diagnostics);
options.warm_cold_compare_enabled = logical(options.warm_cold_compare_enabled);
options.candidate_selection_enabled = logical(options.candidate_selection_enabled);
options.boundary_record_enabled = logical(options.boundary_record_enabled);
options.pid_cascade_high_rate_enabled = logical( ...
    options.pid_cascade_high_rate_enabled);
options.inner_as_input_enabled = logical( ...
    options.inner_as_input_enabled);
options.smooth_saturation_enabled = logical( ...
    options.smooth_saturation_enabled);
options.inner_as_input_reserve_margin_enabled = logical( ...
    options.inner_as_input_reserve_margin_enabled);
options.inner_as_input_reserve_margin_m = double(options.inner_as_input_reserve_margin_m);
options.initial_state_perturbation = double(options.initial_state_perturbation(:));
options.added_mass_enabled = logical(options.added_mass_enabled);
options.predictor_horizon = double(options.predictor_horizon);
options.predictor_substeps_override = double(options.predictor_substeps_override);
options.warm_sqp_only = logical(options.warm_sqp_only);
options.controller_cache_enabled = logical(options.controller_cache_enabled);
options.controller_cache_key = string(options.controller_cache_key);
options.controller_cache_reset = logical(options.controller_cache_reset);
if isempty(options.nmpc_state_lower_override)
    options.nmpc_state_lower_override = [];
    options.nmpc_state_upper_override = [];
else
    options.nmpc_state_lower_override = double(options.nmpc_state_lower_override(:));
    options.nmpc_state_upper_override = double(options.nmpc_state_upper_override(:));
    assert(numel(options.nmpc_state_lower_override)==12 && ...
        numel(options.nmpc_state_upper_override)==12 && ...
        all(options.nmpc_state_lower_override<=options.nmpc_state_upper_override), ...
        'nmpc state bound overrides must be ordered 12-vectors.');
end
if isempty(options.nmpc_input_lower_override)
    options.nmpc_input_lower_override = [];
    options.nmpc_input_upper_override = [];
else
    options.nmpc_input_lower_override = double(options.nmpc_input_lower_override(:));
options.nmpc_input_upper_override = double(options.nmpc_input_upper_override(:));
    assert(numel(options.nmpc_input_lower_override)==4 && ...
        numel(options.nmpc_input_upper_override)==4 && ...
        all(isfinite(options.nmpc_input_lower_override)) && ...
        all(isfinite(options.nmpc_input_upper_override)) && ...
        all(options.nmpc_input_lower_override<=options.nmpc_input_upper_override), ...
        'nmpc input bound overrides must be ordered finite 4-vectors.');
end
options.constraint_row_scale_mode = lower(string(options.constraint_row_scale_mode));
assert(ismember(options.constraint_row_scale_mode, ...
    ["inherit","default","none","reverse","jacobian_inf"]), ...
    'Unsupported constraint row scaling mode.');
options.K_eta_override = double(options.K_eta_override);
options.K_omega_override = double(options.K_omega_override);
options.rate_feedback_filter_mode = lower(string(options.rate_feedback_filter_mode));
options.rate_feedback_filter_center_Hz = double( ...
    options.rate_feedback_filter_center_Hz);
options.rate_feedback_filter_Q = double(options.rate_feedback_filter_Q);
options.rate_feedback_filter_cutoff_Hz = double(options.rate_feedback_filter_cutoff_Hz);
options.attitude_feedback_filter_mode = lower( ...
    string(options.attitude_feedback_filter_mode));
options.attitude_feedback_filter_centres_Hz = double( ...
    options.attitude_feedback_filter_centres_Hz(:));
options.attitude_feedback_filter_Q = double(options.attitude_feedback_filter_Q);
options.attitude_feedback_filter_axes = logical( ...
    options.attitude_feedback_filter_axes(:));
assert(ismember(options.attitude_feedback_filter_mode, ...
    ["none","double_notch_so3"]), ...
    'Unsupported attitude-feedback filter mode.');
assert(numel(options.attitude_feedback_filter_centres_Hz)==2 && ...
    all(isfinite(options.attitude_feedback_filter_centres_Hz)) && ...
    all(options.attitude_feedback_filter_centres_Hz>0), ...
    'Attitude feedback notch centers must be a positive 2-vector.');
assert(isfinite(options.attitude_feedback_filter_Q) && ...
    options.attitude_feedback_filter_Q>0, ...
    'Attitude feedback notch Q must be positive.');
assert(numel(options.attitude_feedback_filter_axes)==3, ...
    'Attitude feedback filter axes must have three components.');
options.outer_state_filter_mode = lower(string(options.outer_state_filter_mode));
assert(ismember(options.outer_state_filter_mode,["rectangular","double_notch"]), ...
    'Unsupported outer-state filter mode.');
if ~isstruct(options.filter_anchor_yaw_unwrap) || ...
        ~isfield(options.filter_anchor_yaw_unwrap,'enabled')
    options.filter_anchor_yaw_unwrap = struct('enabled',true);
end
options.filter_anchor_yaw_unwrap.enabled = logical( ...
    options.filter_anchor_yaw_unwrap.enabled);
if ~isstruct(options.filter_anchor_reanchor)
    options.filter_anchor_reanchor = struct;
end
if ~isfield(options.filter_anchor_reanchor,'enabled')
    options.filter_anchor_reanchor.enabled = true;
end
if ~isfield(options.filter_anchor_reanchor,'threshold_rad')
    options.filter_anchor_reanchor.threshold_rad = pi/2;
end
if ~isfield(options.filter_anchor_reanchor,'continuity_tol_rad')
    options.filter_anchor_reanchor.continuity_tol_rad = 1e-3;
end
options.filter_anchor_reanchor.enabled = logical( ...
    options.filter_anchor_reanchor.enabled);
options.filter_anchor_reanchor.threshold_rad = double( ...
    options.filter_anchor_reanchor.threshold_rad);
options.filter_anchor_reanchor.continuity_tol_rad = double( ...
    options.filter_anchor_reanchor.continuity_tol_rad);
assert(isfinite(options.filter_anchor_reanchor.threshold_rad) && ...
    options.filter_anchor_reanchor.threshold_rad>0 && ...
    options.filter_anchor_reanchor.threshold_rad<pi, ...
    'Re-anchor threshold must lie in (0,pi).');
assert(isfinite(options.filter_anchor_reanchor.continuity_tol_rad) && ...
    options.filter_anchor_reanchor.continuity_tol_rad>0, ...
    'Continuity tolerance must be positive.');
assert(ismember(options.rate_feedback_filter_mode,["none","notch","butterworth","butterworth_axis"]), ...
    'Unsupported rate-feedback filter mode.');
options.input_rate_enabled = logical(options.input_rate_enabled);
options.relaxed_attitude_enabled = logical(options.relaxed_attitude_enabled);
options.control_steps_override = double(options.control_steps_override);
options.input_rate_du_max = double(options.input_rate_du_max(:));
options.input_rate_soft_enabled = logical(options.input_rate_soft_enabled);
options.input_rate_soft_rho = double(options.input_rate_soft_rho);
assert(isfinite(options.input_rate_soft_rho) && options.input_rate_soft_rho>0, ...
    'input_rate_soft_rho must be positive.');
assert(numel(options.input_rate_du_max)==4, ...
    'input_rate_du_max must have four components.');
options.lambda_tau_override = double(options.lambda_tau_override);
if isempty(options.Q_Delta_override)
    options.Q_Delta_override = [];
else
    options.Q_Delta_override = double(options.Q_Delta_override);
end
options.nmpc_frequency_margin_enabled = ...
    logical(options.nmpc_frequency_margin_enabled);
options.nmpc_frequency_lower_Hz = double(options.nmpc_frequency_lower_Hz);
options.nmpc_frequency_upper_Hz = double(options.nmpc_frequency_upper_Hz);
if options.nmpc_frequency_margin_enabled
    assert(isfinite(options.nmpc_frequency_lower_Hz) && ...
        isfinite(options.nmpc_frequency_upper_Hz) && ...
        options.nmpc_frequency_lower_Hz>0 && ...
        options.nmpc_frequency_upper_Hz>options.nmpc_frequency_lower_Hz, ...
        'The NMPC frequency bounds must be finite, positive, and ordered.');
end
options.held_enabled = logical(options.held_enabled);
options.stop_on_consecutive_held = logical(options.stop_on_consecutive_held);
options.stop_on_max_consecutive_held = logical(options.stop_on_max_consecutive_held);
options.stop_on_held_fraction_excess = ...
    logical(options.stop_on_held_fraction_excess);
options.max_held_fraction = double(options.max_held_fraction);
assert(isfinite(options.max_held_fraction) && options.max_held_fraction>0 ...
    && options.max_held_fraction<1, ...
    'max_held_fraction must lie strictly between zero and one.');
options.held_fraction_use_completed_steps = ...
    logical(options.held_fraction_use_completed_steps);
options.stop_on_position_error = logical(options.stop_on_position_error);
options.max_position_error_m = double(options.max_position_error_m);
options.max_consecutive_held = double(options.max_consecutive_held);
assert(isfinite(options.max_position_error_m) && options.max_position_error_m>0, ...
    'max_position_error_m must be positive.');
assert(isfinite(options.max_consecutive_held) && options.max_consecutive_held>=1 && ...
    options.max_consecutive_held==round(options.max_consecutive_held), ...
    'max_consecutive_held must be a positive integer.');
options.solver_fallback_enabled = logical(options.solver_fallback_enabled);
options.sqp_max_iter = double(options.sqp_max_iter);
options.ipopt_fallback_max_iter = double(options.ipopt_fallback_max_iter);
options.best_iterate_enabled = logical(options.best_iterate_enabled);
options.stop_on_best_iterate_run = logical(options.stop_on_best_iterate_run);
options.max_best_iterate_run = double(options.max_best_iterate_run);
options.residual_gate_enabled = logical(options.residual_gate_enabled);
options.record_raw_plant_state = logical(options.record_raw_plant_state);
assert(isfinite(options.max_best_iterate_run) && options.max_best_iterate_run>=1 && ...
    options.max_best_iterate_run==round(options.max_best_iterate_run), ...
    'max_best_iterate_run must be a positive integer.');
end

function d3 = run_warm_cold_compare_local(scenario,controller,checkpoint_history, ...
    fallback_history,held_history,attempted_steps)
%RUN_WARM_COLD_COMPARE_LOCAL Offline warm/cold comparison on one saved checkpoint.
% The two solves are diagnostic only and are performed after the closed-loop
% loop has ended, so neither can alter the online trajectory.
d3 = struct('enabled',true,'step_index',NaN,'selection_reason',"", ...
    'warm',struct,'cold',struct);
if attempted_steps<1 || isempty(checkpoint_history)
    d3.selection_reason = "no attempted checkpoint";
    return
end
preferred = 44;
if scenario=="spiral", preferred=51; end
preferred = min(preferred,attempted_steps);
candidate = find((fallback_history(1:attempted_steps) | ...
    held_history(1:attempted_steps)),1,'first');
if isempty(candidate), candidate=preferred; end
if candidate>numel(checkpoint_history) || isempty(checkpoint_history{candidate})
    d3.selection_reason = "requested failure checkpoint unavailable";
    d3.step_index = candidate;
    return
end
cp = checkpoint_history{candidate};
d3.step_index = candidate;
d3.selection_reason = "first fallback/held checkpoint";
% A copy receives a unique log prefix so the diagnostic solve cannot replace
% the online per-step diary.
compare_controller = controller;
if isfield(compare_controller,'sqp_log_prefix')
    compare_controller.sqp_log_prefix = char(string(compare_controller.sqp_log_prefix)+ ...
        sprintf('_compare_step%03d',candidate));
end
init_warm = struct('forward_roll_enabled',true,'use_previous_optimal',true, ...
    'physical_gate_enabled',false,'active_set_logging',false);
init_cold = init_warm;
init_cold.use_previous_optimal=false;
d3.warm = run_compare_case(compare_controller,cp,cp.warm,init_warm,candidate);
d3.cold = run_compare_case(compare_controller,cp,struct,init_cold,candidate);
end

function arm = run_compare_case(controller,cp,warm,initialization,step_index)
arm = struct('status',"EXCEPTION",'success',false,'n_call_QP',NaN, ...
    'iterations',NaN,'objective',NaN,'inf_pr',NaN,'inf_du',NaN, ...
    'physical_residuals',nan(6,1),'exception_text',"");
try
    out = solve_nmpc_step(controller,cp.x,cp.X_reference,cp.u_previous, ...
        cp.w_hat,warm,step_index,true,initialization);
    arm.status = get_struct_string_local(out,'return_status',"");
    arm.success = logical(get_struct_scalar_local(out,'converged',false));
    arm.iterations = nmpc_iteration_count_history_local(out);
    arm.objective = get_struct_scalar_local(out,'cost',NaN);
    arm.inf_pr = get_struct_scalar_local(out,'solver_inf_pr',NaN);
    arm.inf_du = get_struct_scalar_local(out,'solver_inf_du',NaN);
    if isfield(out,'solver_stats') && isstruct(out.solver_stats)
        st=out.solver_stats;
        if isfield(st,'n_call_QP'), arm.n_call_QP=double(st.n_call_QP); end
        if isfield(st,'iter_count') && ~isfinite(arm.n_call_QP), arm.n_call_QP=double(st.iter_count); end
    end
        arm.physical_residuals = nan(6,1);
    if isfield(out,'exception_text'), arm.exception_text=string(out.exception_text); end
catch exception
    arm.exception_text=string(exception.message);
end
end

function value = get_struct_scalar_local(s,name,default)
value=default;
if isstruct(s) && isfield(s,name) && ~isempty(s.(name))
    try, value=double(s.(name)); catch, value=default; end
end
end

function value = get_struct_string_local(s,name,default)
value=default;
if isstruct(s) && isfield(s,name), value=string(s.(name)); end
end

function reference = make_reference(scenario,cfg,duration_s)
if any(scenario==["figure8","spiral","sphere","wall"]) && isnan(duration_s)
    % The four named scenes read their stored reference and its Np*Ts tail.
    % A caller that supplies an explicit duration gets the maneuver generator
    % instead.
    reference = make_scene_reference(scenario,cfg);
elseif scenario=="sphere" || scenario=="wall"
    reference = load_planner_reference(scenario,cfg);
else
    if isnan(duration_s)
        duration_s = 30;
    end
    reference = generate_maneuver_reference(scenario,cfg,duration_s);
end

end

function controller = apply_pid_override(controller,override)
%APPLY_PID_OVERRIDE Override the PID gains only.
% This helper accepts the eight PID gain matrices and the two integral
% limits, and nothing else.
names = {'position','attitude','integral_limit'};
for i = 1:numel(names)
    name = names{i};
    if isfield(override,name) && isstruct(override.(name))
        fields = fieldnames(override.(name));
        for j = 1:numel(fields)
            f = fields{j};
            if ~isfield(controller,name) || ~isfield(controller.(name),f)
                error('Unsupported PID override field %s.%s.',name,f);
            end
            controller.(name).(f) = override.(name).(f);
        end
    end
end
end

function X = reference_horizon(reference,index,horizon)
indices = min(index+(0:horizon),size(reference,2));
X = reference(:,indices);
end

function X = unwrap_reference_horizon(X,psi_anchor)
%FILTER_ANCHOR_UNWRAP_REFERENCE_HORIZON Put all reference yaw samples on one branch.
if isempty(X)
    return
end
X(9,1) = unwrap_yaw_to_branch(X(9,1),psi_anchor);
for k = 2:size(X,2)
    X(9,k) = unwrap_yaw_to_branch(X(9,k),X(9,k-1));
end
end

function theta = filter_theta_log(filter,x_bar)
if isfield(filter,'reference_rotation')
    R = rotation_body_to_global(x_bar(7:9));
    theta = norm(so3_log_local(RotationProduct(filter.reference_rotation',R)));
else
    theta = NaN;
end
end

function v = so3_log_local(R)
[U,~,V] = svd(R); s = sign(det(U*V')); if s==0, s=1; end
R = U*diag([1,1,s])*V'; c = min(1,max(-1,(trace(R)-1)/2)); th = acos(c);
sk = [R(3,2)-R(2,3);R(1,3)-R(3,1);R(2,1)-R(1,2)];
if th<1e-10
    v = 0.5*sk;
elseif pi-th<1e-7
    [Ve,De] = eig((R+eye(3))/2); [~,i] = max(real(diag(De)));
    ax = real(Ve(:,i)); v = th*ax/max(norm(ax),eps);
else
    v = th/(2*sin(th))*sk;
end
end

function R = RotationProduct(A,B)
% Keep the expression above readable while making the product explicit.
R = A*B;
end

function w_hat = observer_estimate(z,x,u,cfg,eta_reference)
%OBSERVERESTIMATE Return only the six-component observer estimate.
[~,w_hat] = observer_rhs(z,x,u,cfg,eta_reference); %#ok<ASGLU>
end

function failed = is_implicit_root_failure(message)
%IS_IMPLICIT_ROOT_FAILURE Identify the explicit implicit-trapezoid failure.
text = lower(string(message));
failed = contains(text,"implicit") && contains(text,"root") && ...
    (contains(text,"trapezoid") || contains(text,"predictor"));
end

function denominator = held_fraction_denominator(options,control_index,required_steps,completed_steps)
% The retained-step budget is measured against completed or attempted
% steps.  The required-horizon denominator is used unless the option asks
% for the completed-step one.
if options.held_fraction_use_completed_steps
    denominator = max(1,completed_steps);
else
    denominator = max(1,required_steps);
end
end

function [count,failure_count,status_summary,iteration_summary,records,ipopt_status] = ...
    summarize_qp_step_local(output)
%SUMMARIZE_QP_STEP_LOCAL Extract the full SQP and QP ledger of one step.
count = 0; failure_count = 0; records = table;
status_summary = ""; iteration_summary = ""; ipopt_status = "";
if ~isstruct(output), return; end
if isfield(output,'qp_status') && ~isempty(output.qp_status)
    status = string(output.qp_status(:));
    count = numel(status);
    failure_count = sum(status=="QP FAILED");
    status_summary = strjoin(cellstr(status),"|");
end
if isfield(output,'qp_records') && istable(output.qp_records)
    records = output.qp_records;
    if height(records)>0 && ismember('nwsr_consumed',records.Properties.VariableNames)
        iteration_summary = strjoin(cellstr(string(records.nwsr_consumed(:))),"|");
    end
end
if isfield(output,'ipopt_status')
    ipopt_status = string(output.ipopt_status);
end
if isfield(output,'sqp_attempt_qp_status') && ...
        ~isempty(output.sqp_attempt_qp_status) && count==0
    status = string(output.sqp_attempt_qp_status(:));
    count = numel(status);
    failure_count = sum(status=="QP FAILED");
    status_summary = strjoin(cellstr(status),"|");
    if isfield(output,'sqp_attempt_qp_records') && ...
            istable(output.sqp_attempt_qp_records)
        records = output.sqp_attempt_qp_records;
        if height(records)>0 && ismember('nwsr_consumed',records.Properties.VariableNames)
            iteration_summary = strjoin(cellstr(string(records.nwsr_consumed(:))),"|");
        end
    end
end
end

function control_log = make_control_log(indices,Ts,valid_control, ...
    solver_used,solver_status,solver_converged,solver_fallback, ...
    solver_fallback_reason,solver_inf_pr,solver_inf_du,solver_iterations, ...
    solver_objective,exception_text,qp_count,qp_failure_count, ...
    qp_status_summary,qp_iteration_summary,ipopt_status,held, ...
    held_consecutive,held_run_length,held_reason, ...
    implicit_root_failed,unconverged_applied,unconverged_run_length, ...
    unconverged_inf_pr,unconverged_inf_du,initial_guess_source, ...
    initial_guess_rate_violation,initial_guess_box_violation, ...
    initial_guess_dynamic_violation,sqp_cold_used,sqp_cold_accepted, ...
    sqp_cold_status,sqp_cold_iterations,sqp_cold_inf_pr,sqp_cold_inf_du, ...
    sqp_cold_objective,sqp_cold_exception, ...
    relaxed_accept_original_accept,relaxed_accept, ...
    relaxed_gate_source)
%MAKE_CONTROL_LOG Persist every attempted outer-loop solve, stops included.
control_step = indices(:);
time_s = (control_step-1)*Ts;
plant_interval_applied = ismember(control_step,valid_control(:));
control_log = table(control_step,time_s,plant_interval_applied, ...
    solver_used(indices),solver_status(indices),solver_converged(indices), ...
    solver_fallback(indices),solver_fallback_reason(indices), ...
    solver_inf_pr(indices),solver_inf_du(indices),solver_objective(indices), ...
    solver_iterations(indices), ...
    exception_text(indices),qp_count(indices),qp_failure_count(indices), ...
    qp_status_summary(indices),qp_iteration_summary(indices),ipopt_status(indices), ...
    initial_guess_source(indices),initial_guess_rate_violation(indices), ...
    initial_guess_box_violation(indices),initial_guess_dynamic_violation(indices), ...
    held(indices), ...
    held_consecutive(indices),held_run_length(indices),held_reason(indices), ...
    implicit_root_failed(indices), ...
    unconverged_applied(indices),unconverged_run_length(indices), ...
    unconverged_inf_pr(indices),unconverged_inf_du(indices), ...
    sqp_cold_used(indices),sqp_cold_accepted(indices), ...
    sqp_cold_status(indices),sqp_cold_iterations(indices), ...
    sqp_cold_inf_pr(indices),sqp_cold_inf_du(indices), ...
    sqp_cold_objective(indices), ...
    sqp_cold_exception(indices), ...
    relaxed_accept_original_accept(indices),relaxed_accept(indices), ...
    relaxed_gate_source(indices), ...
    'VariableNames',{'ControlStep','Time_s','PlantIntervalApplied', ...
    'SolverUsed','SolverStatus','SolverConverged','SolverFallback', ...
    'SolverFallbackReason','InfPr','InfDu','Objective','SolverIterations', ...
    'ExceptionText','QPCount','QPFailureCount','QPStatusSummary', ...
    'QPIterationSummary','IPOPTStatus', ...
    'InitialGuessSource','InitialRateViolation','InitialBoxViolation', ...
    'InitialDynamicViolation', ...
    'Held','HeldConsecutive','HeldRunLength', ...
    'HeldReason','ImplicitTrapezoidRootFailed','UnconvergedApplied', ...
    'UnconvergedRunLength','UnconvergedInfPr','UnconvergedInfDu', ...
    'SQPColdUsed','SQPColdAccepted','SQPColdStatus','SQPColdIterations', ...
    'SQPColdInfPr','SQPColdInfDu','SQPColdObjective', ...
    'SQPColdException','OriginalAccept', ...
    'RelaxedAccept','RelaxedGateSource'});
end

function count = nmpc_iteration_count_history_local(output)
% Per-control-step solver iteration count.
count = NaN;
if ~isstruct(output) || ~isfield(output,'solver_stats') || ...
        ~isstruct(output.solver_stats)
    return
end
stats = output.solver_stats;
if isfield(stats,'iter_count')
    count = double(stats.iter_count);
elseif isfield(stats,'iterations') && isstruct(stats.iterations) && ...
        isfield(stats.iterations,'inf_pr')
    count = numel(stats.iterations.inf_pr)-1;
end
end

function result = add_run_diagnostics(result)
%ADD_RUN_DIAGNOSTICS Summarize one run without touching the control law.
w_hat = result.w_hat_attempted;
if isempty(w_hat)
    result.max_w_hat_norm = NaN;
    result.max_w_hat_step_change_norm = NaN;
else
    result.max_w_hat_norm = max(vecnorm(w_hat,2,1));
    if size(w_hat,2)>1
        result.max_w_hat_step_change_norm = max(vecnorm(diff(w_hat,1,2),2,1));
    else
        result.max_w_hat_step_change_norm = 0;
    end
end
if isempty(result.inner_component_saturation_fraction)
    result.delta_p_saturation_fraction = NaN;
    result.delta_y_saturation_fraction = NaN;
else
    result.delta_p_saturation_fraction = mean( ...
        result.inner_component_saturation_fraction(3,:),'omitnan');
    result.delta_y_saturation_fraction = mean( ...
        result.inner_component_saturation_fraction(4,:),'omitnan');
end
frequency = result.input_applied(1:2,:);
lower = result.nmpc_frequency_lower_Hz;
upper = result.nmpc_frequency_upper_Hz;
tolerance = 1e-10;
if isempty(frequency)
    result.frequency_margin_lower_hit_count = zeros(2,1);
    result.frequency_margin_upper_hit_count = zeros(2,1);
else
    result.frequency_margin_lower_hit_count = ...
        sum(abs(frequency-lower)<=tolerance,2);
    result.frequency_margin_upper_hit_count = ...
        sum(abs(frequency-upper)<=tolerance,2);
end
if isempty(result.averaged_state)
    result.maximum_abs_attitude_deg = NaN;
    result.maximum_period_average_omega_radps = NaN;
else
    result.maximum_abs_attitude_deg = rad2deg(max(abs( ...
        result.averaged_state(7:8,:)),[],'all'));
    result.maximum_period_average_omega_radps = max(vecnorm( ...
        result.averaged_state(10:12,:),2,1));
end
end

function metrics = tracking_metrics(result,scenario,root)
if isempty(result.state)
    metrics = empty_metrics;
    return
end
if isfield(result,'averaged_state') && ...
        isequal(size(result.averaged_state),size(result.reference_state))
    metric_state = result.averaged_state;
else
    metric_state = result.state(1:12,:);
end
error = metric_state-result.reference_state;
error(7:9,:) = atan2(sin(error(7:9,:)),cos(error(7:9,:)));
if all(isfinite(metric_state(:))) && all(isfinite(result.reference_state(:)))
    canonical = compute_tracking_metrics(result);
    metrics.position_rmse_m = canonical.position_rmse_m;
    metrics.attitude_rmse_rad = canonical.attitude_rmse_rad;
    metrics.attitude_rmse_deg = canonical.attitude_rmse_deg;
    metrics.rollpitch_rmse_deg = canonical.rollpitch_rmse_deg;
    metrics.heading_rmse_rad = canonical.heading_rmse_rad;
    metrics.heading_rmse_deg = canonical.heading_rmse_deg;
    metrics.position_max_m = canonical.position_max_m;
    metrics.max_tilt_deg = canonical.max_tilt_deg;
else
    metrics.position_rmse_m = sqrt(mean(sum(error(1:3,:).^2,1),'omitnan'));
    metrics.attitude_rmse_rad = sqrt(mean(sum(error(7:9,:).^2,1),'omitnan'));
    metrics.attitude_rmse_deg = rad2deg(metrics.attitude_rmse_rad);
    metrics.rollpitch_rmse_deg = rad2deg(sqrt(mean(sum(error(7:8,:).^2,1),'omitnan')));
    metrics.heading_rmse_rad = sqrt(mean(error(9,:).^2,'omitnan'));
    metrics.heading_rmse_deg = rad2deg(metrics.heading_rmse_rad);
    metrics.position_max_m = max(vecnorm(error(1:3,:),2,1),[],'omitnan');
    metrics.max_tilt_deg = NaN;
end
if isempty(result.saturated)
    metrics.input_saturation_fraction = NaN;
elseif isfield(result,'inner_saturation_fraction') && ...
        ~isempty(result.inner_saturation_fraction)
    metrics.input_saturation_fraction = ...
        mean(result.inner_saturation_fraction(:),'omitnan');
else
    metrics.input_saturation_fraction = mean(result.saturated);
end
metrics.minimum_obstacle_clearance_m = ...
    obstacle_clearance(metric_state(1:3,:),scenario,root);
metrics.unstable = result.unstable;
end

function [accepted,metrics] = evaluate_residual_gate(command,controller)
%EVALUATE_RESIDUAL_GATE Raw physical residual gate.
% metrics = [position; velocity; attitude; angular-rate; rate; input-box].
accepted = false;
metrics = nan(6,1);
if ~isfield(command,'raw_constraint_value') || isempty(command.raw_constraint_value)
    return
end
raw = double(command.raw_constraint_value(:));
Np = controller.Np; nx = controller.nx;
nDyn = nx*(Np+1);
if numel(raw) < nDyn
    return
end
dyn = reshape(raw(nx+(1:nx*Np)),nx,Np);
metrics(1) = max(abs(dyn(1:3,:)),[],'all');
metrics(2) = max(abs(dyn(4:6,:)),[],'all');
metrics(3) = max(abs(dyn(7:9,:)),[],'all');
metrics(4) = max(abs(dyn(10:12,:)),[],'all');
nRate = numel(raw)-nDyn;
if nRate>0
    rate = raw(nDyn+(1:nRate));
    lo = controller.lbg(nDyn+(1:nRate));
    hi = controller.ubg(nDyn+(1:nRate));
    metrics(5) = max([0;lo-rate;rate-hi]);
else
    metrics(5) = 0;
end
if isfield(command,'U') && ~isempty(command.U)
    uu = double(command.U(:));
    lo = repmat(controller.cfg.input.lower,controller.Np,1);
    hi = repmat(controller.cfg.input.upper,controller.Np,1);
    metrics(6) = max([0;lo-uu;uu-hi]);
else
    metrics(6) = NaN;
end
accepted = all(isfinite(metrics)) && ...
    metrics(1)<=1e-3 && metrics(2)<=1e-3 && metrics(3)<=1e-3 && ...
    metrics(4)<=1e-2 && metrics(5)<=1e-9 && metrics(6)<=1e-9;
end

function [candidate,metrics,source,accepted] = ...
        evaluate_relaxed_accept(command,controller,u_previous)
%EVALUATE_RELAXED_ACCEPT Parallel SQP acceptance path.
% The four gates are local to the call site.  IPOPT recovery points are
% never candidates; the recovery wrapper exposes the first SQP result in
% command.sqp_attempt even when the status gate would retain it.
candidate = struct;
metrics = nan(5,1); % [abs(inf_pr), objective, initial objective, box, rate]
source = "";
accepted = false;
if ~isstruct(command)
    return
end
candidate = command;
source = "command";
if isfield(command,'sqp_attempt') && isstruct(command.sqp_attempt) && ...
        ~isempty(fieldnames(command.sqp_attempt))
    candidate = command.sqp_attempt;
    source = "sqp_attempt";
elseif isfield(command,'solver_used') && ...
        startsWith(string(command.solver_used),"ipopt")
    source = "ipopt_not_eligible";
    return
end
if ~isfield(candidate,'U') || isempty(candidate.U) || ...
        size(candidate.U,1)~=controller.nu
    source = source+":no_U";
    return
end
if isfield(candidate,'solver_inf_pr')
    inf_pr = abs(double(candidate.solver_inf_pr));
else
    inf_pr = NaN;
end
if isfield(candidate,'cost')
    objective = double(candidate.cost);
else
    objective = NaN;
end
if isfield(candidate,'initial_guess_objective')
    initial_objective = double(candidate.initial_guess_objective);
else
    initial_objective = NaN;
end
u1 = double(candidate.U(:,1));
lo = double(controller.cfg.input.lower(:));
hi = double(controller.cfg.input.upper(:));
box_violation = max([0;lo-u1;u1-hi]);
du = inf(controller.nu,1);
if isfield(controller,'rate_constraints_enabled') && ...
        logical(controller.rate_constraints_enabled) && ...
        isfield(controller,'input_rate_du_max')
    du = double(controller.input_rate_du_max(:));
elseif isfield(controller,'cfg') && isfield(controller.cfg,'input_rate') && ...
        isfield(controller.cfg.input_rate,'enabled') && ...
        logical(controller.cfg.input_rate.enabled)
    du = double(controller.cfg.input_rate.du_max(:));
end
rate_violation = max([0;abs(u1-double(u_previous(:)))-du]);
metrics = [inf_pr;objective;initial_objective;box_violation;rate_violation];
% Tolerate round-off at the two bound residuals only.  The solver residual
% and objective gates are untouched; this is a read-only re-evaluation of a
% retained SQP attempt.
accepted = isfinite(inf_pr) && inf_pr<=1e-6 && ...
    isfinite(objective) && isfinite(initial_objective) && ...
    objective<=initial_objective && ...
    isfinite(box_violation) && box_violation<=1e-9 && ...
    isfinite(rate_violation) && rate_violation<=1e-9 && ...
    objective<1e6;
if ~accepted
    source = source+":rejected";
else
    source = source+":accepted";
end
end

function [metrics,accepted] = stage_gate_from_output(command,controller)
%STAGE_GATE_FROM_OUTPUT Raw physical residuals of one solver return.
% Same six blocks and thresholds as the residual gate, but this neither
% alters acceptance nor feeds a point back to the controller.
metrics = nan(6,1);
accepted = false;
if ~isstruct(command) || ~isfield(command,'raw_constraint_value') || ...
        isempty(command.raw_constraint_value)
    return
end
raw = double(command.raw_constraint_value(:));
Np = controller.Np; nx = controller.nx;
nDyn = nx*(Np+1);
if numel(raw)<nDyn
    return
end
dyn = reshape(raw(nx+(1:nx*Np)),nx,Np);
metrics(1) = max(abs(dyn(1:3,:)),[],'all');
metrics(2) = max(abs(dyn(4:6,:)),[],'all');
metrics(3) = max(abs(dyn(7:9,:)),[],'all');
metrics(4) = max(abs(dyn(10:12,:)),[],'all');
nRate = numel(raw)-nDyn;
if nRate>0
    rate = raw(nDyn+(1:nRate));
    lo = controller.lbg(nDyn+(1:nRate));
    hi = controller.ubg(nDyn+(1:nRate));
    metrics(5) = max([0;lo-rate;rate-hi]);
else
    metrics(5) = 0;
end
if isfield(command,'U') && ~isempty(command.U)
    uu = double(command.U(:));
    lo = repmat(controller.cfg.input.lower,controller.Np,1);
    hi = repmat(controller.cfg.input.upper,controller.Np,1);
    metrics(6) = max([0;lo-uu;uu-hi]);
else
    metrics(6) = NaN;
end
accepted = all(isfinite(metrics)) && metrics(1)<=1e-3 && ...
    metrics(2)<=1e-3 && metrics(3)<=1e-3 && metrics(4)<=1e-2 && ...
    metrics(5)<=1e-9 && metrics(6)<=1e-9;
end

function [sqp_status,sqp_iter,sqp_pr,sqp_du,sqp_qp,ipopt_status, ...
        ipopt_iter,ipopt_pr,ipopt_du,ipopt_qp] = solver_meta(command)
%ACTIVE_SET_SOLVER_META Extract both SQP and IPOPT records without changing
% any solver decision.
sqp_status=""; sqp_iter=NaN; sqp_pr=NaN; sqp_du=NaN; sqp_qp=strings(0,1);
ipopt_status=""; ipopt_iter=NaN; ipopt_pr=NaN; ipopt_du=NaN; ipopt_qp=strings(0,1);
first = command;
if isstruct(command) && isfield(command,'sqp_attempt') && ...
        isstruct(command.sqp_attempt)
    first = command.sqp_attempt;
end
if isstruct(first) && ~isempty(fieldnames(first))
    if isfield(first,'return_status'), sqp_status=string(first.return_status); end
    if isfield(first,'solver_stats') && isstruct(first.solver_stats) && ...
            isfield(first.solver_stats,'iter_count')
        sqp_iter=double(first.solver_stats.iter_count);
    elseif isstruct(command) && isfield(command,'sqp_attempt_iterations')
        sqp_iter=double(command.sqp_attempt_iterations);
    end
    if isfield(first,'solver_inf_pr'), sqp_pr=double(first.solver_inf_pr); end
    if isfield(first,'solver_inf_du'), sqp_du=double(first.solver_inf_du); end
    if isfield(first,'qp_status'), sqp_qp=string(first.qp_status(:)); end
end
is_ipopt = isstruct(command) && ((isfield(command,'solver_fallback') && ...
    logical(command.solver_fallback)) || ...
    (isfield(command,'solver_used') && string(command.solver_used)=="ipopt-fallback"));
if is_ipopt
    if isfield(command,'return_status'), ipopt_status=string(command.return_status); end
    if isfield(command,'solver_stats') && isstruct(command.solver_stats) && ...
            isfield(command.solver_stats,'iter_count')
        ipopt_iter=double(command.solver_stats.iter_count);
    end
    if isfield(command,'solver_inf_pr'), ipopt_pr=double(command.solver_inf_pr); end
    if isfield(command,'solver_inf_du'), ipopt_du=double(command.solver_inf_du); end
    if isfield(command,'qp_status'), ipopt_qp=string(command.qp_status(:)); end
end
end

function [box_lo,box_hi,rate_lo,rate_hi,box_total,rate_total,delta_p_max,detail] = ...
        active_set_summary(command,u_previous,controller)
%ACTIVE_SET_ACTIVE_SUMMARY Count stage-wise active input/rate constraints.
box_lo=nan(4,1); box_hi=nan(4,1); rate_lo=nan(4,1); rate_hi=nan(4,1);
box_total=NaN; rate_total=NaN; delta_p_max=NaN; detail="";
if ~isstruct(command) || ~isfield(command,'U') || isempty(command.U)
    detail="no finite returned U"; return
end
U=double(command.U);
if isvector(U), U=reshape(U,controller.nu,controller.Np); end
if size(U,1)~=4, detail="unexpected U shape"; return; end
tol=1e-6;
lo=double(controller.cfg.input.lower(:)); hi=double(controller.cfg.input.upper(:));
box_l=abs(U-lo)<=tol; box_h=abs(U-hi)<=tol;
box_lo=sum(box_l,2); box_hi=sum(box_h,2); box_total=sum(box_l|box_h,'all');
delta_p_max=max(U(3,:));
if isfield(controller.cfg,'input_rate') && ...
        isfield(controller.cfg.input_rate,'enabled') && ...
        logical(controller.cfg.input_rate.enabled)
    if isfield(controller.cfg.input_rate,'du_max')
        du=double(controller.cfg.input_rate.du_max(:));
    else
        du=inf(4,1);
    end
    d=[U(:,1)-double(u_previous(:)),diff(U,1,2)];
    rate_l=abs(d+du)<=tol; rate_h=abs(d-du)<=tol;
    rate_lo=sum(rate_l,2); rate_hi=sum(rate_h,2);
    rate_total=sum(rate_l|rate_h,'all');
else
    rate_lo=zeros(4,1); rate_hi=zeros(4,1); rate_total=0;
    rate_l=false(4,size(U,2)); rate_h=rate_l;
end
names=["f_L","f_R","delta_p","delta_y"];
tokens=strings(0,1);
for j=1:4
    if any(box_l(j,:)), tokens(end+1)=names(j)+" box-lo stages="+mat2str(find(box_l(j,:))); end %#ok<AGROW>
    if any(box_h(j,:)), tokens(end+1)=names(j)+" box-hi stages="+mat2str(find(box_h(j,:))); end %#ok<AGROW>
    if any(rate_l(j,:)), tokens(end+1)=names(j)+" rate-lo stages="+mat2str(find(rate_l(j,:))); end %#ok<AGROW>
    if any(rate_h(j,:)), tokens(end+1)=names(j)+" rate-hi stages="+mat2str(find(rate_h(j,:))); end %#ok<AGROW>
end
if isempty(tokens), detail="none"; else, detail=strjoin(tokens,"; "); end
end

function z = zero_residual_observer_state_local(x,cfg)
%ZERO_RESIDUAL_OBSERVER_STATE_LOCAL Initialise z so w_hat starts at zero.
v_G = x(4:6);
eta = x(7:9);
omega_B = x(10:12);
R = rotation_body_to_global(eta);
v_B = R'*v_G;
y = [cfg.predictor.mass*v_B;cfg.predictor.inertia*omega_B];
z = -cfg.observer.Lambda*y;
end

function metrics = empty_metrics
names = {'position_rmse_m','attitude_rmse_rad','heading_rmse_rad', ...
    'input_saturation_fraction','minimum_obstacle_clearance_m'};
for index = 1:numel(names)
    metrics.(names{index}) = NaN;
end
metrics.unstable = true;
end

function clearance = obstacle_clearance(position,scenario,root)
if scenario~="sphere" && scenario~="wall"
    clearance = inf;
    return
end
planner_directory = fullfile(root,'..','planner');
addpath(planner_directory);
cfg = planner_config(scenario,"step2_independent");
values = zeros(0,size(position,2));
for obstacle = 1:size(cfg.spheres.centers,2)
    delta = position-cfg.spheres.centers(:,obstacle);
    values(end+1,:) = sqrt(sum(delta.^2,1)) ...
        -(cfg.spheres.radii(obstacle)+cfg.obstacle_inflation); %#ok<AGROW>
end
for obstacle = 1:size(cfg.cylinders.centers_xy,2)
    delta = position(1:2,:)-cfg.cylinders.centers_xy(:,obstacle);
    values(end+1,:) = sqrt(sum(delta.^2,1)) ...
        -(cfg.cylinders.radii(obstacle)+cfg.obstacle_inflation); %#ok<AGROW>
end
for obstacle = 1:size(cfg.boxes.centers,2)
    half_size = cfg.boxes.half_sizes(:,obstacle)+cfg.obstacle_inflation;
    delta = abs(position-cfg.boxes.centers(:,obstacle))-half_size;
    outside = sqrt(sum(max(delta,0).^2,1));
    inside = min(max(delta,[],1),0);
    values(end+1,:) = outside+inside; %#ok<AGROW>
end
if isempty(values)
    clearance = inf;
else
    clearance = min(values,[],'all');
end
end
