function [xdot,diagnostic] = plant_rhs(t,x,u,cfg,nonideal)
%PLANT_RHS Wingbeat-resolved 6-DoF plant with independent wing phases.
% Internal state is [p_G;v_G;eta_ZYX;omega_B;chi_L;chi_R]. No linear
% damping term is used: relative-inflow aerodynamics remain in the BEM.

if nargin<5
    nonideal = struct;
end
assert(numel(x)==14,'Plant state must include 12 rigid-body states and 2 phases.');
p_G = x(1:3); %#ok<NASGU>
v_G = x(4:6);
eta = x(7:9);
omega_B = x(10:12);
phase = x(13:14);
R = rotation_body_to_global(eta);
wind_G = wind_velocity_global(t,nonideal);
v_air_B = R'*(v_G-wind_G);
op = fwmav.makeCase('wingbeat_plant',v_air_B,omega_B,u,phase);
wrench_aero_B = fwmav.instantaneousBEM(0,cfg.plant.aero_grid,op, ...
    cfg.plant.aero_model,true);

wrench_added_mass_B = zeros(6,1);
added_mass_diagnostic = struct('force_B',zeros(3,1), ...
    'moment_B',zeros(3,1),'norm_N',0,'dU_perp_dt',zeros(0,3));

wrench_external_B = zeros(6,1);
if isfield(nonideal,'external_wrench_function') ...
        && ~isempty(nonideal.external_wrench_function)
    wrench_external_B = nonideal.external_wrench_function(t,x,u);
end
force_B = wrench_aero_B(1:3)+wrench_added_mass_B(1:3) ...
    +wrench_external_B(1:3);
torque_B = wrench_aero_B(4:6)+wrench_added_mass_B(4:6) ...
    +wrench_external_B(4:6);
mass = cfg.plant.mass;
inertia = cfg.plant.inertia;
xdot = zeros(14,1);
xdot(1:3) = v_G;
xdot(4:6) = R*force_B/mass-[0;0;cfg.plant.gravity];
xdot(7:9) = euler_rate_matrix(eta)*omega_B;
xdot(10:12) = inertia\(-cross(omega_B,inertia*omega_B)+torque_B);
xdot(13:14) = 2*pi*u(1:2);

if nargout>1
    diagnostic.R_B_to_G = R;
    diagnostic.wind_G = wind_G;
    diagnostic.v_air_B = v_air_B;
    diagnostic.aero_wrench_B = wrench_aero_B;
    diagnostic.added_mass_wrench_B = wrench_added_mass_B;
    diagnostic.total_aero_wrench_B = wrench_aero_B+wrench_added_mass_B;
    diagnostic.added_mass = added_mass_diagnostic;
    diagnostic.external_wrench_B = wrench_external_B;
end
end
