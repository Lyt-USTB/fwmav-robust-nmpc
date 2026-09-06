function [F_omega,tau_omega] = rate_wrench(omega_B,cfg)
%RATE_WRENCH Rate-dependent aerodynamic wrench term.
% The term is enabled by default when the optional switch is absent.

omega_B = omega_B(:);
assert(numel(omega_B)==3,'omega_B must be a three-vector.');
enabled = true;
if isfield(cfg,'predictor') && isfield(cfg.predictor,'rate_wrench') && ...
        isfield(cfg.predictor.rate_wrench,'enabled')
    enabled = logical(cfg.predictor.rate_wrench.enabled);
end
if ~enabled
    F_omega = zeros(3,1);
    tau_omega = zeros(3,1);
    return
end

C_omega = [0, 8.0140357301e-3, 0; ...
          -2.0325436200e-2, 0, 0; ...
           0, 0, 0];
D_omega = diag([1.8959952924e-3, 1.7819490687e-3, ...
                 9.7295364223e-3]);
if isfield(cfg,'predictor') && isfield(cfg.predictor,'rate_wrench')
    s = cfg.predictor.rate_wrench;
    if isfield(s,'C_omega'), C_omega = double(s.C_omega); end
    if isfield(s,'D_omega'), D_omega = double(s.D_omega); end
end
assert(isequal(size(C_omega),[3 3]) && isequal(size(D_omega),[3 3]), ...
    'C_omega and D_omega must be 3-by-3.');
F_omega = -C_omega*omega_B;
tau_omega = -D_omega*omega_B;
end
