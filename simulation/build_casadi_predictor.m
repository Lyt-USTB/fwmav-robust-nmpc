function predictor = build_casadi_predictor(cfg,name_suffix)
%BUILD_CASADI_PREDICTOR Cycle-averaged 12-state CasADi model.

arguments
    cfg struct
    name_suffix (1,1) string = "default"
end
import casadi.*
fopts = struct;
if isfield(cfg.predictor,'casadi_codegen_jit') && ...
        logical(cfg.predictor.casadi_codegen_jit)
    % JIT path.  Keep the optimisation flag conservative so the
    % floating-point semantics are preserved.
    fopts = struct('jit',true,'compiler','shell', ...
        'jit_options',struct('flags','-O2'));
end
switch lower(string(cfg.predictor.model_type))
    case "gamma6"
        gamma = build_casadi_gamma6(cfg.predictor.lut, ...
            cfg.predictor.aero_scale_ratio,name_suffix);
    otherwise
        error('Unknown predictor model type: %s',cfg.predictor.model_type);
end
x = MX.sym('x',12,1);
u = MX.sym('u',4,1);
w_hat = MX.sym('w_hat',6,1);
eta_reference = MX.sym('eta_reference',3,1);
v_G = x(4:6);
eta = x(7:9);
omega_B = x(10:12);
R = symbolic_rotation(eta);
v_B = R'*v_G;
R_reference = symbolic_rotation(eta_reference);
use_so3_error = true;
if isfield(cfg,'attitude_inner') && ...
        isfield(cfg.attitude_inner,'so3_error') && ...
        isfield(cfg.attitude_inner.so3_error,'enabled')
    use_so3_error = logical(cfg.attitude_inner.so3_error.enabled);
end
if use_so3_error
    attitude_error_symbolic = symbolic_so3_log_local(R'*R_reference);
else
    attitude_error_symbolic = eta_reference-eta;
end
% State-dependent physical actuator increment.  The simpler proxy is used
% when this branch is off.
use_inner_as_input = false;
use_smooth_saturation = false;
P_inner = DM(zeros(4,4));
if isfield(cfg.predictor,'inner_as_input') && ...
        isfield(cfg.predictor.inner_as_input,'enabled')
    use_inner_as_input = logical(cfg.predictor.inner_as_input.enabled);
    if use_inner_as_input
        assert(isfield(cfg.predictor.inner_as_input,'P_inner'), ...
            'P_inner is required when input-increment modeling is enabled.');
        P_inner = DM(double(cfg.predictor.inner_as_input.P_inner));
        assert(isequal(size(P_inner),[4 4]), ...
            'P_inner must be 4-by-4.');
    end
end
u_gamma = u;
if use_inner_as_input
    omega_command_168 = cfg.predictor.K_att*attitude_error_symbolic;
    tau_inner_168 = -cfg.predictor.K_omega*(omega_B-omega_command_168);
    delta_physical_168 = P_inner*[DM(zeros(1,1));tau_inner_168];
    u_gamma = u+delta_physical_168;
    if isfield(cfg.predictor,'smooth_saturation') && ...
            isfield(cfg.predictor.smooth_saturation,'enabled')
        use_smooth_saturation = logical(cfg.predictor.smooth_saturation.enabled);
    end
else
    if isfield(cfg,'inner_budget') && ...
            isfield(cfg.inner_budget,'enabled') && ...
            logical(cfg.inner_budget.enabled) && ...
            isfield(cfg.inner_budget,'apply_to_gamma') && ...
            logical(cfg.inner_budget.apply_to_gamma)
        budget_cfg = cfg.inner_budget;
        Gpinv = DM(double(budget_cfg.G_pinv));
        Katt = DM(double(budget_cfg.K_att));
        Komega = DM(double(budget_cfg.K_omega));
        omega_inner_command = Katt*attitude_error_symbolic;
        tau_inner = -Komega*(omega_B-omega_inner_command);
        delta_inner = Gpinv*[DM(zeros(1,1));tau_inner];
        u_gamma = u+delta_inner;
    end
end
u_sat = u_gamma;
if use_smooth_saturation
    lo169 = DM(double(cfg.input.lower(:)));
    hi169 = DM(double(cfg.input.upper(:)));
    eps169 = 0.01*(hi169-lo169);
    u_sat = 0.5*(u_gamma+lo169+sqrt((u_gamma-lo169).^2+eps169.^2));
    u_sat = 0.5*(u_sat+hi169-sqrt((u_sat-hi169).^2+eps169.^2));
end
wrench_aero = gamma.function(u_sat);
force_B = wrench_aero(1:3)-cfg.predictor.damping_body*v_B+w_hat(1:3);
% The same even-in-speed lift increment as predictor_rhs and observer_rhs.
% The field is optional and defaults to enabled.
use_quadratic_lift = true;
quadratic_lift_gain = DM([0.0035578780077290153; ...
                   0.0095922981754420350; ...
                   0.0057755782265702296]);
if isfield(cfg.predictor,'quadratic_lift')
    quadratic_lift_cfg = cfg.predictor.quadratic_lift;
    if isfield(quadratic_lift_cfg,'enabled'), use_quadratic_lift = logical(quadratic_lift_cfg.enabled); end
    if isfield(quadratic_lift_cfg,'g'), quadratic_lift_gain = DM(double(quadratic_lift_cfg.g(:))); end
end
if use_quadratic_lift
    F_quad = MX.zeros(3,1);
    F_quad(3) = quadratic_lift_gain(1)*v_B(1)^2 + ...
        quadratic_lift_gain(2)*v_B(2)^2 + quadratic_lift_gain(3)*v_B(3)^2;
    force_B = force_B+F_quad;
end
omega_command_pred_B = cfg.predictor.K_att*attitude_error_symbolic;
tau_inner_pred_B = -cfg.predictor.K_omega*( ...
    omega_B-omega_command_pred_B);
tau_v_pred_B = MX.zeros(3,1);
if isfield(cfg.predictor,'velocity_torque') && ...
        isfield(cfg.predictor.velocity_torque,'enabled') && ...
        logical(cfg.predictor.velocity_torque.enabled)
    velocity_torque_cfg = cfg.predictor.velocity_torque;
    D_tau = DM(double(velocity_torque_cfg.D_tau));
    tau_v_pred_B = -D_tau*v_B;
    if lower(string(velocity_torque_cfg.model))=="linear_quadratic"
        E_tau_map = DM(double(velocity_torque_cfg.E_tau));
        tau_v_pred_B = tau_v_pred_B-E_tau_map*(abs(v_B).*v_B);
    elseif lower(string(velocity_torque_cfg.model))~="linear"
        error('Unsupported tau_v model: %s',velocity_torque_cfg.model);
    end
end
% The calibrated rate-dependent aerodynamic term appears in the predictor
% CasADi graph as well as in predictor_rhs and observer_rhs.
use_rate_wrench = true;
if isfield(cfg.predictor,'rate_wrench') && ...
        isfield(cfg.predictor.rate_wrench,'enabled')
    use_rate_wrench = logical(cfg.predictor.rate_wrench.enabled);
end
if use_rate_wrench
    C_omega = DM([0, 8.0140357301e-3, 0; ...
              -2.0325436200e-2, 0, 0; ...
               0, 0, 0]);
    D_omega = DM(diag([1.8959952924e-3, 1.7819490687e-3, ...
                    9.7295364223e-3]));
    if isfield(cfg.predictor,'rate_wrench')
        rate_wrench_cfg = cfg.predictor.rate_wrench;
        if isfield(rate_wrench_cfg,'C_omega'), C_omega = DM(double(rate_wrench_cfg.C_omega)); end
        if isfield(rate_wrench_cfg,'D_omega'), D_omega = DM(double(rate_wrench_cfg.D_omega)); end
    end
    assert(all(size(C_omega)==[3 3]) && all(size(D_omega)==[3 3]), ...
        'C_omega and D_omega must be 3-by-3.');
    force_omega = -C_omega*omega_B;
    tau_omega = -D_omega*omega_B;
else
    force_omega = MX.zeros(3,1);
    tau_omega = MX.zeros(3,1);
end
force_B = force_B+force_omega;
if use_inner_as_input
    % The inner torque has already entered through Gamma6(u_gamma).
    torque_B = wrench_aero(4:6)+tau_v_pred_B+tau_omega+w_hat(4:6);
else
    torque_B = wrench_aero(4:6)+tau_v_pred_B+tau_omega+ ...
        tau_inner_pred_B+w_hat(4:6);
end
mass = cfg.predictor.mass;
inertia = cfg.predictor.inertia;
xdot = MX.zeros(12,1);
xdot(1:3) = v_G;
xdot(4:6) = R*force_B/mass-[0;0;cfg.predictor.gravity];
xdot(7:9) = symbolic_euler_rate_matrix(eta)*omega_B;
xdot(10:12) = solve(inertia, ...
    -symbolic_cross(omega_B,inertia*omega_B)+torque_B);
predictor.rhs = Function(sprintf('predictor_rhs_%s',char(name_suffix)), ...
    {x,u,w_hat,eta_reference},{xdot}, ...
    {'x','u','w_hat','eta_reference'},{'xdot'},fopts);
predictor.omega_command = Function(sprintf('predictor_omega_command_%s',char(name_suffix)), ...
    {x,eta_reference},{omega_command_pred_B},{'x','eta_reference'}, ...
    {'omega_command_B'},fopts);
predictor.inner_torque = Function(sprintf('predictor_inner_torque_%s',char(name_suffix)), ...
    {x,eta_reference},{tau_inner_pred_B},{'x','eta_reference'}, ...
    {'tau_inner_B'},fopts);
predictor.A = Function(sprintf('predictor_A_%s',char(name_suffix)), ...
    {x,u,w_hat,eta_reference},{jacobian(xdot,x)}, ...
    {'x','u','w_hat','eta_reference'},{'A'},fopts);
predictor.B = Function(sprintf('predictor_B_%s',char(name_suffix)), ...
    {x,u,w_hat,eta_reference},{jacobian(xdot,u)}, ...
    {'x','u','w_hat','eta_reference'},{'B'},fopts);
predictor.gamma = gamma;
end

function v = symbolic_so3_log_local(R)
% Differentiable local SO(3) log.  For theta<1e-6, use the analytic
% coefficient series theta/(2 sin(theta)) = 1/2+theta^2/12+7theta^4/720.
import casadi.*
sk = [R(3,2)-R(2,3); R(1,3)-R(3,1); R(2,1)-R(1,2)];
% Keep both the norm and the regular branch finite at the identity.  CasADi
% differentiates both branches of if_else when forming the DARE Jacobian;
% an unguarded sqrt(||sk||^2) followed by theta/(2*s) therefore creates a
% symbolic 0/0 even though the small-angle branch is selected numerically.
s = 0.5*sqrt(sum1(sk.^2) + 1e-24);
c = 0.5*(trace(R)-1);
theta = atan2(s,c);
coef_series = 0.5 + theta^2/12 + 7*theta^4/720;
% Use a finite dummy denominator only in the branch that is not selected at
% small angles; for ordinary angles this is exactly theta/(2*s), avoiding a
% measurable 1e-12 bias in the CasADi/numeric consistency gate.
s_den = if_else(s<1e-6,1,s);
coef_regular = theta/(2*s_den);
coef = if_else(s<1e-6,coef_series,coef_regular);
v = coef*sk;
end

function R = symbolic_rotation(eta)
phi = eta(1); theta = eta(2); psi = eta(3);
cphi = cos(phi); sphi = sin(phi);
ctheta = cos(theta); stheta = sin(theta);
cpsi = cos(psi); spsi = sin(psi);
R = [cpsi*ctheta, cpsi*stheta*sphi-spsi*cphi, ...
        cpsi*stheta*cphi+spsi*sphi; ...
     spsi*ctheta, spsi*stheta*sphi+cpsi*cphi, ...
        spsi*stheta*cphi-cpsi*sphi; ...
     -stheta, ctheta*sphi, ctheta*cphi];
end

function E = symbolic_euler_rate_matrix(eta)
phi = eta(1); theta = eta(2);
E = [1,sin(phi)*tan(theta),cos(phi)*tan(theta); ...
     0,cos(phi),-sin(phi); ...
     0,sin(phi)/cos(theta),cos(phi)/cos(theta)];
end

function value = symbolic_cross(a,b)
value = [a(2)*b(3)-a(3)*b(2); ...
         a(3)*b(1)-a(1)*b(3); ...
         a(1)*b(2)-a(2)*b(1)];
end
