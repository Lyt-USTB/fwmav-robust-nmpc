function output = solve_ltv_mpc_step(controller,x,X_reference,u_previous,warm)
%SOLVE_LTV_MPC_STEP Solve one reference-linearized constrained QP.

if nargin<5
    warm = struct;
end
cfg = controller.cfg;
nx = controller.nx;
nu = controller.nu;
Np = controller.Np;
assert(isequal(size(X_reference),[nx,Np+1]));
Ts = cfg.predictor.sample_time;
u_star = cfg.input.trim;
w_zero = zeros(6,1);
nE = nx*(Np+1);
nU = nu*Np;
nvar = nE+nU;
H = zeros(nvar);
linear = zeros(nvar,1);
Qe = cfg.cost.Sx'\(cfg.cost.Q/cfg.cost.Sx);
Re = cfg.cost.Su'\(cfg.cost.R/cfg.cost.Su);
Rde = cfg.cost.Su'\(cfg.cost.Rd/cfg.cost.Su);
Pe = cfg.cost.Sx'\(controller.P/cfg.cost.Sx);

for k = 1:Np
    e_index = (k-1)*nx+(1:nx);
    u_index = nE+(k-1)*nu+(1:nu);
    H(e_index,e_index) = H(e_index,e_index)+2*Qe;
    H(u_index,u_index) = H(u_index,u_index)+2*Re;
    linear(u_index) = linear(u_index)-2*Re*u_star;
    if k==1
        H(u_index,u_index) = H(u_index,u_index)+2*Rde;
        linear(u_index) = linear(u_index)-2*Rde*u_previous;
    else
        previous_index = nE+(k-2)*nu+(1:nu);
        H(u_index,u_index) = H(u_index,u_index)+2*Rde;
        H(previous_index,previous_index) = ...
            H(previous_index,previous_index)+2*Rde;
        H(u_index,previous_index) = H(u_index,previous_index)-2*Rde;
        H(previous_index,u_index) = H(previous_index,u_index)-2*Rde;
    end
end
terminal_index = Np*nx+(1:nx);
H(terminal_index,terminal_index) = ...
    H(terminal_index,terminal_index)+2*Pe;
H = (H+H')/2;

Aeq = zeros(nx*(Np+1),nvar);
beq = zeros(nx*(Np+1),1);
Aeq(1:nx,1:nx) = eye(nx);
beq(1:nx) = x(:)-X_reference(:,1);
for k = 1:Np
    x_reference = X_reference(:,k);
    next_reference = X_reference(:,k+1);
    eta_reference = x_reference(7:9);
    A_c = full(controller.predictor.A( ...
        x_reference,u_star,w_zero,eta_reference));
    B_c = full(controller.predictor.B( ...
        x_reference,u_star,w_zero,eta_reference));
    f_c = full(controller.predictor.rhs( ...
        x_reference,u_star,w_zero,eta_reference));
    left = eye(nx)-Ts*A_c/2;
    A_d = left\(eye(nx)+Ts*A_c/2);
    B_d = left\(Ts*B_c);
    affine_c = left\(Ts*(f_c-A_c*x_reference-B_c*u_star));
    dynamics_offset = A_d*x_reference+affine_c-next_reference;
    row = k*nx+(1:nx);
    current_e = (k-1)*nx+(1:nx);
    next_e = k*nx+(1:nx);
    current_u = nE+(k-1)*nu+(1:nu);
    Aeq(row,next_e) = eye(nx);
    Aeq(row,current_e) = -A_d;
    Aeq(row,current_u) = -B_d;
    beq(row) = dynamics_offset;
end

lb = -inf(nvar,1);
ub = inf(nvar,1);
for k = 1:Np
    index = nE+(k-1)*nu+(1:nu);
    lb(index) = cfg.input.lower;
    ub(index) = cfg.input.upper;
end
if isfield(warm,'decision') && numel(warm.decision)==nvar
    initial = warm.decision;
else
    initial = [zeros(nE,1);repmat(u_star,Np,1)];
end
[decision,cost,exitflag,solver_output] = quadprog(H,linear,[],[], ...
    Aeq,beq,lb,ub,initial,controller.options);
if isempty(decision)
    decision = initial;
end
E = reshape(decision(1:nE),nx,Np+1);
U = reshape(decision(nE+(1:nU)),nu,Np);
u_raw = U(:,1);
u_applied = min(cfg.input.upper,max(cfg.input.lower,u_raw));
output.u_raw = u_raw;
output.u_applied = u_applied;
output.E = E;
output.U = U;
output.decision = decision;
output.cost = cost;
output.exitflag = exitflag;
output.solver_output = solver_output;
output.converged = exitflag>0;
output.max_equality_error = norm(Aeq*decision-beq,inf);
end
