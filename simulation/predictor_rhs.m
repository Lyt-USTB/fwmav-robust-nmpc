function [xdot,diagnostic] = predictor_rhs( ...
    x,u,w_hat,cfg,eta_reference,wrench_aero_B)
%PREDICTOR_RHS Cycle-average predictor with the inner cascade.

if nargin<5
    eta_reference = zeros(3,1);
end

x = x(:);
u = u(:);
w_hat = w_hat(:);
assert(numel(x)==12 && numel(w_hat)==6);
assert(numel(eta_reference)==3);
v_G = x(4:6);
eta = x(7:9);
omega_B = x(10:12);
R = rotation_body_to_global(eta);
v_B = R'*v_G;

% When enabled, the predictor represents the same physical actuator
% increment as the inner loop.  This branch ignores a cached Gamma6(u)
% value, because delta_physical depends on x.
use_inner_as_input = false;
use_smooth_saturation = false;
P_inner = [];
if isfield(cfg,'predictor') && ...
        isfield(cfg.predictor,'inner_as_input') && ...
        isfield(cfg.predictor.inner_as_input,'enabled')
    use_inner_as_input = logical(cfg.predictor.inner_as_input.enabled);
    if use_inner_as_input
        assert(isfield(cfg.predictor.inner_as_input,'P_inner'), ...
            'P_inner is required when input-increment modeling is enabled.');
        P_inner = double(cfg.predictor.inner_as_input.P_inner);
        assert(isequal(size(P_inner),[4 4]) && all(isfinite(P_inner),'all'), ...
            'P_inner must be a finite 4-by-4 matrix.');
    end
end
use_so3_error = true;
if isfield(cfg,'attitude_inner') && ...
        isfield(cfg.attitude_inner,'so3_error') && ...
        isfield(cfg.attitude_inner.so3_error,'enabled')
    use_so3_error = logical(cfg.attitude_inner.so3_error.enabled);
end
if use_so3_error
    attitude_error_pred = so3_log_vector_local( ...
        rotation_body_to_global(eta)' * rotation_body_to_global(eta_reference(:)));
else
    attitude_error_pred = eta_reference(:)-eta;
end
omega_command_pred_B = cfg.predictor.K_att*attitude_error_pred;
tau_inner_pred_B = -cfg.predictor.K_omega*(omega_B-omega_command_pred_B);
if use_inner_as_input
    delta_physical = P_inner*[0;tau_inner_pred_B];
    u_gamma = u+delta_physical;
    if isfield(cfg.predictor,'smooth_saturation') && ...
            isfield(cfg.predictor.smooth_saturation,'enabled')
        use_smooth_saturation = logical(cfg.predictor.smooth_saturation.enabled);
    end
    u_sat = u_gamma;
    if use_smooth_saturation
        lo = double(cfg.input.lower(:));
        hi = double(cfg.input.upper(:));
        sat_eps = 0.01*(hi-lo);
        u_sat = 0.5*(u_gamma+lo+sqrt((u_gamma-lo).^2+sat_eps.^2));
        u_sat = 0.5*(u_sat+hi-sqrt((u_sat-hi).^2+sat_eps.^2));
    end
    wrench_aero_B = predictor_wrench(cfg,u_sat,'nmpc_prediction');
else
    delta_physical = zeros(4,1);
    u_gamma = u;
    u_sat = u;
    if nargin<6 || isempty(wrench_aero_B)
        wrench_aero_B = predictor_wrench(cfg,u,'nmpc_prediction');
    end
end

force_model_B = wrench_aero_B(1:3) ...
    - cfg.predictor.damping_body*v_B+w_hat(1:3);
F_quad = quadratic_lift(v_B,cfg);
force_model_B = force_model_B+F_quad;
tau_v_pred_B = velocity_torque(v_B,cfg);
[F_omega,tau_omega] = rate_wrench(omega_B,cfg);
force_model_B = force_model_B+F_omega;
if use_inner_as_input
    torque_model_B = wrench_aero_B(4:6)+tau_v_pred_B+tau_omega+w_hat(4:6);
else
    torque_model_B = wrench_aero_B(4:6)+tau_v_pred_B+tau_omega+ ...
        tau_inner_pred_B+w_hat(4:6);
end
mass = cfg.predictor.mass;
inertia = cfg.predictor.inertia;
xdot = zeros(12,1);
xdot(1:3) = v_G;
xdot(4:6) = R*force_model_B/mass-[0;0;cfg.predictor.gravity];
xdot(7:9) = euler_rate_matrix(eta)*omega_B;
xdot(10:12) = inertia\( ...
    -cross(omega_B,inertia*omega_B)+torque_model_B);
if nargout>1
    diagnostic.R_B_to_G = R;
    diagnostic.v_B = v_B;
    diagnostic.aero_wrench_B = wrench_aero_B;
    diagnostic.u_gamma = u_gamma;
    diagnostic.u_sat = u_sat;
    diagnostic.delta_physical = delta_physical;
    diagnostic.inner_as_input_enabled = use_inner_as_input;
    diagnostic.smooth_saturation_enabled = use_smooth_saturation;
    diagnostic.damping_force_B = -cfg.predictor.damping_body*v_B;
    diagnostic.omega_force_B = F_omega;
    diagnostic.omega_command_B = omega_command_pred_B;
    diagnostic.velocity_torque_B = tau_v_pred_B;
    diagnostic.omega_torque_B = tau_omega;
    diagnostic.inner_torque_B = tau_inner_pred_B;
end
end
