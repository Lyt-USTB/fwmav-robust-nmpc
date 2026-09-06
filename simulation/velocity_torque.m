function tau_v = velocity_torque(v_B,cfg)
%VELOCITY_TORQUE Optional analytic velocity-dependent predictor torque.
v_B = v_B(:);
assert(numel(v_B)==3,'v_B must be a three-vector.');
tau_v = zeros(3,1);
if ~isfield(cfg,'predictor') || ...
        ~isfield(cfg.predictor,'velocity_torque') || ...
        ~isfield(cfg.predictor.velocity_torque,'enabled') || ...
        ~logical(cfg.predictor.velocity_torque.enabled)
    return
end
s = cfg.predictor.velocity_torque;
model = lower(string(s.model));
D = double(s.D_tau);
assert(isequal(size(D),[3 3]),'D_tau must be 3-by-3.');
tau_v = -D*v_B;
if model=="linear_quadratic"
    E = double(s.E_tau);
    assert(isequal(size(E),[3 3]),'E_tau must be 3-by-3.');
    tau_v = tau_v-E*(abs(v_B).*v_B);
elseif model~="linear"
    error('Unsupported tau_v model: %s',model);
end
end
