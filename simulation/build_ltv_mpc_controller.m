function controller = build_ltv_mpc_controller(cfg,name_suffix)
%BUILD_LTV_MPC_CONTROLLER Reference-linearized implicit-trapezoid MPC.

arguments
    cfg struct
    name_suffix (1,1) string = "ltv_mpc"
end
controller.name = char(name_suffix);
controller.cfg = cfg;
controller.predictor = build_casadi_predictor(cfg,name_suffix+"_model");
controller.P = compute_terminal_weight(cfg,controller.predictor);
controller.nx = 12;
controller.nu = 4;
controller.Np = cfg.predictor.horizon;
controller.options = optimoptions('quadprog','Display','off', ...
    'Algorithm','interior-point-convex','ConstraintTolerance',1e-8, ...
    'OptimalityTolerance',1e-8,'MaxIterations',300);
end
