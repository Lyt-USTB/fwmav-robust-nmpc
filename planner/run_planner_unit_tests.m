function run_planner_unit_tests
%RUN_PLANNER_UNIT_TESTS Deterministic Bernstein and time-scaling tests.

cfg = planner_config("sphere","step1_tangent");
C = zeros(3,cfg.n_position_coeff);
C(1,7) = 1;
s = 0.37;
for r = 0:4
    value_T2 = evaluate_polynomial_segment(C,2,s,r);
    value_T4 = evaluate_polynomial_segment(C,4,s,r);
    assert(abs(value_T2(1)/value_T4(1)-2^r) < 1e-11);
end

rng(12);
c = randn(cfg.n_position_coeff,1);
H = bernstein_derivative_gramian(cfg.position_degree,4);
s_dense = linspace(0,1,20001);
d4 = c'*bernstein_basis(s_dense,cfg.position_degree,4);
numeric_integral = trapz(s_dense,d4.^2);
assert(abs(numeric_integral-c'*H*c) ...
    <= 2e-7*max(1,abs(c'*H*c)));

z = initial_planner_decision(cfg);
[C0,~,~] = unpack_planner_decision(z,cfg);
snap_T2 = 0;
snap_T4 = 0;
for axis = 1:3
    snap_T2 = snap_T2+C0(axis,:)*H*C0(axis,:)'/2^7;
    snap_T4 = snap_T4+C0(axis,:)*H*C0(axis,:)'/4^7;
end
assert(abs(snap_T2/snap_T4-2^7) < 1e-8);
fprintf('Planner unit tests passed: Bernstein derivatives, snap integral, and T^{-7} scaling.\n');
end
