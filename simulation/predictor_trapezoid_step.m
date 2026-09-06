function x_next = predictor_trapezoid_step( ...
    x,u,w_hat,cfg,eta_reference_left,eta_reference_right, ...
    wrench_aero_B)
%PREDICTOR_TRAPEZOID_STEP Implicit trapezoidal predictor discretization.

if nargin<5
    eta_reference_left = zeros(3,1);
end
if nargin<6
    eta_reference_right = eta_reference_left;
end
if nargin<7 || isempty(wrench_aero_B)
    % Gamma6 depends only on u. Evaluate it once and reuse the exact
    % floating-point result at both ends of the implicit trapezoid.
    wrench_aero_B = predictor_wrench(cfg,u,"nmpc_prediction");
end

Ts = cfg.predictor.sample_time;
f0 = predictor_rhs(x,u,w_hat,cfg,eta_reference_left,wrench_aero_B);
residual = @(candidate) candidate-x-Ts/2*( ...
    f0+predictor_rhs(candidate,u,w_hat,cfg,eta_reference_right,wrench_aero_B));
initial = x+Ts*f0;
% Construct the fsolve options once without changing the numerical
% residual or its derivative path.
persistent fsolve_options
if isempty(fsolve_options)
    fsolve_options = optimoptions('fsolve','Display','off', ...
        'FunctionTolerance',1e-12,'StepTolerance',1e-12, ...
        'OptimalityTolerance',1e-12,'MaxIterations',50);
end
[x_next,~,exitflag] = fsolve(residual,initial,fsolve_options);
assert(exitflag>0,'Implicit trapezoidal predictor root solve failed.');
end
