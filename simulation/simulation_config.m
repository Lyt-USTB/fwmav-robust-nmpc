function cfg = simulation_config(lut_path)
%SIMULATION_CONFIG Shared simulation configuration.

arguments
    lut_path (1,1) string = ""
end
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'aero'));
if lut_path == ""
    % The cycle-averaged wrench map, tabulated over +/-45 degrees of
    % dihedral and yaw-linkage travel.
    lut_path = fullfile(root,'aero','Gamma6_LUT_wide45_chordneg.mat');
end
data = load(lut_path,'lut');
lut = data.lut;
% Cache the cubic-spline coefficients once.  This is an algebraically
% identical evaluation path: the LUT values, grids and interpolation
% convention are the same.
lut = prepare_gamma6_spline_cache(lut);

cfg.random_seed = 31031;
cfg.plant.mass = 0.1026;
cfg.plant.inertia = diag([3.35,5.55,3.59])*1e-4;
cfg.plant.gravity = 9.81;
cfg.plant.integration_step = 0.5e-3;
cfg.plant.aero_model = fwmav.calibratedModel();
cfg.plant.aero_grid = fwmav.prepareSpanGrid(40,cfg.plant.aero_model);
cfg.plant.aero_elements = 40;

cfg.predictor.mass = cfg.plant.mass;
cfg.predictor.inertia = cfg.plant.inertia;
cfg.predictor.gravity = cfg.plant.gravity;
cfg.predictor.damping_body = diag([0.109323315316475, ...
    0.273495369957689, 0.062123142729031]);
cfg.predictor.aero_scale_ratio = 1.0;
cfg.predictor.sample_time = 0.05;
% Number of implicit-trapezoid substeps inside one outer control interval.
% One substep is the default; a caller may ask for more.
cfg.predictor.discrete_substeps = 1;
% Prediction horizon: N_p = 20.
cfg.predictor.horizon = 20;
cfg.predictor.lut = lut;
cfg.predictor.lut_path = char(lut_path);
cfg.predictor.model_type = 'Gamma6';
cfg.predictor.gamma_ref_fit = struct;
% Calibration coefficients.  The velocity-torque and rate-wrench terms come
% from the chord-downward remeasurement; the force-side C_v and the
% quadratic lift keep their earlier calibration.
cfg.predictor.velocity_torque = struct('enabled',true,'model','linear', ...
    'D_tau',[-5.9771928639243352e-19, -0.013033208746098122, -1.9653919956728747e-7; ...
              0.0037721960944548222, -8.8214080020917604e-20, -1.8470188273427756e-19; ...
              2.8291472107248505e-5, -1.7854917897355305e-20, -2.2866373345820054e-20], ...
    'E_tau',zeros(3));
cfg.predictor.rate_wrench = struct('enabled',true, ...
    'C_omega',[0, 0.0049143017823069192, -2.019818549328207e-7; ...
              -0.01242045819325604, 0, 1.9120333842117962e-22; ...
               1.422793233261276e-7, 0, 0], ...
    'D_omega',[0.00084565530420301223, 0, 0; ...
               0, 0.001426375636462631, -2.7426653378312009e-8; ...
               0, 2.637828460181741e-8, 0.0097295364222612091]);

cfg.attitude_inner.K_att = diag([2.5,13.75,2.5]);
% Use a body-coordinate SO(3) attitude error in all three isomorphic
% inner-loop model paths.
cfg.attitude_inner.so3_error = struct('enabled',true);
cfg.attitude_inner.base_rate_gains_Nms_per_rad = ...
    [3.35e-3;3.0525e-2;3.59e-3];
cfg.attitude_inner.gain_scale = 1;
cfg.attitude_inner.K_omega = diag( ...
    cfg.attitude_inner.base_rate_gains_Nms_per_rad);
% Compatibility fields for readers of older result files.
cfg.rate_inner.base_gains_Nms_per_rad = ...
    cfg.attitude_inner.base_rate_gains_Nms_per_rad;
cfg.rate_inner.gain_scale = cfg.attitude_inner.gain_scale;
cfg.rate_inner.K_omega = cfg.attitude_inner.K_omega;
cfg.predictor.K_att = cfg.attitude_inner.K_att;
cfg.predictor.K_omega = cfg.attitude_inner.K_omega;

cfg.observer.lambda_force = 8;
% Inner-loop torque weight: lambda_tau = 2.
cfg.observer.lambda_torque = 2;
cfg.observer.Lambda = diag([8,8,8,2,2,2]);
% observer_rhs receives the applied actuator input.  Its Gamma6(u_applied)
% already contains the physical inner-loop contribution, so the explicit
% predictor-side tau_inner must not be added a second time.
cfg.observer.no_inner_double_count = struct('enabled',true);

cfg.input.exact_bem_trim = [13.1396393044225;13.1396393044225;0;0];
    % +/-45 deg is the measured hardware limit of the pitch and yaw
    % actuators, not an equivalent-mechanism assumption.  The active LUT is
    % built on the same angular spacing.
    cfg.input.lower = [1.53;1.53;deg2rad(-45);deg2rad(-45)];
    cfg.input.upper = [17.48;17.48;deg2rad(45);deg2rad(45)];
cfg.input.lut_trim_solution = solve_gamma6_lut_trim( ...
    cfg.predictor.lut,cfg.predictor.mass,cfg.predictor.gravity, ...
    cfg.input.lower,cfg.input.upper,cfg.input.exact_bem_trim);
cfg.input.trim = cfg.input.lut_trim_solution.command;
cfg.input.trim_source = 'Gamma6_LUT_self_consistent';

cfg.outer_state_average.hover_frequency_Hz = ...
    mean(cfg.input.exact_bem_trim(1:2));
cfg.outer_state_average.window_duration_s = ...
    1/cfg.outer_state_average.hover_frequency_Hz;
cfg.outer_state_average.window_samples = round( ...
    cfg.outer_state_average.window_duration_s/cfg.plant.integration_step);
assert(cfg.outer_state_average.window_samples==152, ...
    'The wingbeat-average window must be 152 samples.');
% The fixed window is the one the periodic-average model requires.  The
% frequency-matched comb stays available but is not the default.
cfg.outer_state_average.filter_mode = 'rectangular';
cfg.outer_state_average.filter_delay_update = 'fixed_152_samples';
% Reference yaw-rate limit, inherited from Omega_max.
cfg.reference.Omega_max_radps = 2.0;

% Filter re-anchor policy.  The runner also exposes it as options, but
% keeping the decision in the shared config makes it visible at
% construction time.
cfg.reference.filter_anchor_reanchor = struct('enabled',true, ...
    'threshold_rad',pi/2,'continuity_tol_rad',1e-3);
cfg.runtime = struct('max_consecutive_held',20, ...
    'held_fraction_denominator','required_control_steps', ...
    'max_held_fraction',0.10,'max_position_error_m',1.0);

% Optional actuator-command slew constraints.  The default leaves the rate
% unconstrained; set enabled=true and give the per-control-step
% four-component limits to switch them on.
cfg.input_rate.enabled = false;
cfg.input_rate.du_max = inf(4,1);

% Disturbance profile.
cfg.nonideal.periodic_airflow.amplitude_mps = 0.15;
cfg.nonideal.periodic_airflow.frequency_Hz = 0.25;
cfg.nonideal.sensor_noise.sigma = [0.003*ones(3,1); ...
    0.01*ones(3,1);deg2rad(0.3)*ones(3,1); ...
    deg2rad(1)*ones(3,1)];
cfg.nonideal.param_mismatch.mass_ratio = 1.05;
cfg.nonideal.param_mismatch.inertia_ratio = 1.08;
cfg.nonideal.param_mismatch.kappa_ratio = 0.93;

% The state coordinates and weights carry no feature scaling: Sx = I_12.
cfg.cost.Sx = eye(12);
% The actuator feature scale follows the mechanism travel.
cfg.cost.Su = diag([8,8,deg2rad(30),deg2rad(30)]);
cfg.cost.relaxed_attitude.enabled = true;
cfg.cost.relaxed_attitude.Q_uniform = 100*eye(12);
cfg.cost.relaxed_attitude.Q_relaxed = diag([100 100 100,100 100 100,1 1 100,1 1 1]);
if cfg.cost.relaxed_attitude.enabled
    cfg.cost.Q = cfg.cost.relaxed_attitude.Q_relaxed;
else
    cfg.cost.Q = cfg.cost.relaxed_attitude.Q_uniform;
end
cfg.cost.R = 0.1*eye(4);
cfg.cost.Rd = 0.2*eye(4);
% Terminal design.  The DARE matrix is computed first and then scaled in
% compute_terminal_weight; alpha_f is recorded for reporting, and the NLP
% carries no hard terminal constraint.
cfg.cost.terminal_kappa = 2;
cfg.cost.alpha_f = 2.2526;
end
