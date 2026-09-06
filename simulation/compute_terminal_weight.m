function P = compute_terminal_weight(cfg,predictor)
%COMPUTE_TERMINAL_WEIGHT Discrete Riccati terminal weight at hover.

if nargin<2 || isempty(predictor)
    predictor = build_casadi_predictor(cfg,"terminal_weight");
end
x_star = zeros(12,1);
u_star = cfg.input.trim;
w_zero = zeros(6,1);
eta_reference_zero = zeros(3,1);
A_c = full(predictor.A(x_star,u_star,w_zero,eta_reference_zero));
B_c = full(predictor.B(x_star,u_star,w_zero,eta_reference_zero));
Ts = cfg.predictor.sample_time;
left = eye(12)-Ts*A_c/2;
A_d = left\(eye(12)+Ts*A_c/2);
B_d = left\(Ts*B_c);
A_scaled = cfg.cost.Sx\(A_d*cfg.cost.Sx);
B_scaled = cfg.cost.Sx\(B_d*cfg.cost.Su);
R_dare = cfg.cost.R;
% When the increment penalty is overridden, the local trim DARE uses
% R+Q_Delta.  Without an override it uses R alone.
if isfield(cfg,'cost') && isfield(cfg.cost,'dare_R_override') && ...
        ~isempty(cfg.cost.dare_R_override)
    R_dare = cfg.cost.dare_R_override;
end
[P,~,~] = dare(A_scaled,B_scaled,cfg.cost.Q,R_dare);
P = (P+P')/2;
if isfield(cfg,'cost') && isfield(cfg.cost,'terminal_kappa')
    kappa = cfg.cost.terminal_kappa;
else
    kappa = 1;
end
assert(isfinite(kappa) && kappa>0,'terminal_kappa must be positive.');
P = kappa*P;
end
