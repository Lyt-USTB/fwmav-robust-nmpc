function [zdot,w_hat,diagnostic] = observer_rhs( ...
    z,x,u,cfg,eta_reference,wrench_aero_cached,source)
%OBSERVER_RHS Six-dimensional generalized-momentum disturbance observer.

if nargin<5
    eta_reference = zeros(3,1);
end
if nargin<7 || isempty(source)
    source = 'observer';
end

v_G = x(4:6);
eta = x(7:9);
omega_B = x(10:12);
R = rotation_body_to_global(eta);
v_B = R'*v_G;
mass = cfg.predictor.mass;
inertia = cfg.predictor.inertia;

use_inner_as_input = false;
use_smooth_saturation = false;
no_inner_double_count = true;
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
if isfield(cfg,'observer') && ...
        isfield(cfg.observer,'no_inner_double_count') && ...
        isfield(cfg.observer.no_inner_double_count,'enabled')
    no_inner_double_count = logical( ...
        cfg.observer.no_inner_double_count.enabled);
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
    u_gamma = u(:)+delta_physical;
    if isfield(cfg.predictor,'smooth_saturation') && ...
            isfield(cfg.predictor.smooth_saturation,'enabled')
        use_smooth_saturation = logical(cfg.predictor.smooth_saturation.enabled);
    end
    u_sat = u_gamma;
    if use_smooth_saturation
        lo = double(cfg.input.lower(:));
        hi = double(cfg.input.upper(:));
        eps169 = 0.01*(hi-lo);
        u_sat = 0.5*(u_gamma+lo+sqrt((u_gamma-lo).^2+eps169.^2));
        u_sat = 0.5*(u_sat+hi-sqrt((u_sat-hi).^2+eps169.^2));
    end
    % The cached Gamma6(u) belongs to the old nominal path; the new
    % state-dependent increment must be evaluated at u_gamma.
    wrench_aero = predictor_wrench(cfg,u_sat,source);
else
    delta_physical = zeros(4,1);
    u_gamma = u(:);
    u_sat = u(:);
    if nargin<6 || isempty(wrench_aero_cached)
        wrench_aero = predictor_wrench(cfg,u,source);
    else
        wrench_aero = wrench_aero_cached(:);
        assert(numel(wrench_aero)==6, ...
            'Cached observer wrench must have six components.');
    end
end

y = [mass*v_B;inertia*omega_B];
a_force = wrench_aero(1:3)-cfg.predictor.damping_body*v_B ...
    - mass*cfg.predictor.gravity*R'*[0;0;1] ...
    - mass*cross(omega_B,v_B);
F_quad = quadratic_lift(v_B,cfg);
a_force = a_force+F_quad;
[F_omega,tau_omega] = rate_wrench(omega_B,cfg);
a_force = a_force+F_omega;
if use_inner_as_input
    a_torque = -cross(omega_B,inertia*omega_B) ...
        +wrench_aero(4:6)+velocity_torque(v_B,cfg)+tau_omega;
else
    % The observer is fed u_applied.  Gamma6(u_applied) already contains
    % the physical inner-loop contribution, so do not add tau_inner again.
    % The predictor is different: it optimizes u_outer and therefore keeps
    % its analytic tau_inner term explicitly; the two forms are intentional.
    if no_inner_double_count
        a_torque = -cross(omega_B,inertia*omega_B) ...
            +wrench_aero(4:6)+velocity_torque(v_B,cfg)+tau_omega;
    else
        % With the switch off, add the predictor-side inner torque here.
        a_torque = -cross(omega_B,inertia*omega_B) ...
            +wrench_aero(4:6)+velocity_torque(v_B,cfg)+tau_omega+tau_inner_pred_B;
    end
end
a = [a_force;a_torque];
Lambda = cfg.observer.Lambda;
w_hat = z+Lambda*y;
zdot = -Lambda*(z+Lambda*y+a);
if nargout>2
    diagnostic = struct('attitude_error',attitude_error_pred, ...
        'omega_command_B',omega_command_pred_B,'inner_torque_B',tau_inner_pred_B, ...
        'so3_error_enabled',use_so3_error);
end
end
