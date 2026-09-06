function [x_next,mean_wrench_B,mean_total_wrench_B,mean_added_mass_B] = ...
    plant_rk4_step(t,x,u,cfg,nonideal)
%PLANT_RK4_STEP Fixed 0.5-ms RK4 step for the wingbeat-resolved plant.

h = cfg.plant.integration_step;
% The backward-difference added-mass wrench is a physical-sample quantity,
% so compute it once at the step start and share it across all four RK4
% stages.
[k1,d1] = plant_rhs(t,x,u,cfg,nonideal);
[k2,d2] = plant_rhs(t+h/2,x+h*k1/2,u,cfg,nonideal);
[k3,d3] = plant_rhs(t+h/2,x+h*k2/2,u,cfg,nonideal);
[k4,d4] = plant_rhs(t+h,x+h*k3,u,cfg,nonideal);
x_next = x+h*(k1+2*k2+2*k3+k4)/6;
x_next(13:14) = mod(x_next(13:14),2*pi);
mean_wrench_B = (d1.aero_wrench_B+2*d2.aero_wrench_B ...
    +2*d3.aero_wrench_B+d4.aero_wrench_B)/6;
if nargout>=3
    mean_total_wrench_B = (d1.total_aero_wrench_B ...
        +2*d2.total_aero_wrench_B+2*d3.total_aero_wrench_B ...
        +d4.total_aero_wrench_B)/6;
end
if nargout>=4
    mean_added_mass_B = (d1.added_mass_wrench_B ...
        +2*d2.added_mass_wrench_B+2*d3.added_mass_wrench_B ...
        +d4.added_mass_wrench_B)/6;
end
end
