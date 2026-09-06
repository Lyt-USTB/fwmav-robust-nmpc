function z_next = observer_slow_rk4_step( ...
    z,x_bar_start,x_bar_end,u_outer,cfg,eta_reference,wrench_aero_cached)
%OBSERVER_SLOW_RK4_STEP Integrate the observer from averaged slow states.
%
% The high-rate plant state is deliberately absent from this interface.
% A chordal SO(3) midpoint avoids direct Euler-angle interpolation.

if nargin<6
    eta_reference = zeros(3,1);
end
if nargin<7
    wrench_aero_cached = [];
end
h = cfg.plant.integration_step;
x_bar_mid = wingbeat_average_state([x_bar_start(:),x_bar_end(:)]);
k1 = observer_rhs(z,x_bar_start,u_outer,cfg,eta_reference, ...
    wrench_aero_cached);
k2 = observer_rhs(z+h*k1/2,x_bar_mid,u_outer,cfg,eta_reference, ...
    wrench_aero_cached);
k3 = observer_rhs(z+h*k2/2,x_bar_mid,u_outer,cfg,eta_reference, ...
    wrench_aero_cached);
k4 = observer_rhs(z+h*k3,x_bar_end,u_outer,cfg,eta_reference, ...
    wrench_aero_cached);
z_next = z+h*(k1+2*k2+2*k3+k4)/6;
end
