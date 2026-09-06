function output = attitude_inner_command( ...
    u_outer,eta_measured,omega_B,eta_reference,inner)
%ATTITUDE_INNER_COMMAND High-rate onboard attitude and rate cascade.

u_outer = u_outer(:);
eta_measured = eta_measured(:);
omega_B = omega_B(:);
eta_reference = eta_reference(:);
assert(numel(u_outer)==4 && numel(eta_measured)==3 ...
    && numel(omega_B)==3 && numel(eta_reference)==3, ...
    'Attitude-inner dimensions are invalid.');

% Use the local body-frame SO(3) error by default.
use_so3_error = true;
if isfield(inner,'so3_error') && ...
        isfield(inner.so3_error,'enabled')
    use_so3_error = logical(inner.so3_error.enabled);
end
if use_so3_error
    attitude_error = so3_log_vector_local( ...
        rotation_body_to_global(eta_measured)' * ...
        rotation_body_to_global(eta_reference));
else
    attitude_error = eta_reference-eta_measured;
end
omega_command_B = inner.K_att*attitude_error;
rate_error = omega_B-omega_command_B;
tau_inner_B = -inner.K_omega*rate_error;
desired_wrench_increment = [0;tau_inner_B];
% The independent-window map is expressed directly in physical actuator
% coordinates [Hz, Hz, rad, rad].
delta_physical = inner.effectiveness.pseudoinverse ...
    *desired_wrench_increment;
delta_normalized = delta_physical; % compatibility alias for old logs
u_unsaturated = u_outer+delta_physical;
u_applied = min(inner.input_upper,max(inner.input_lower,u_unsaturated));

output.u_outer = u_outer;
output.u_unsaturated = u_unsaturated;
output.u_applied = u_applied;
output.eta_measured = eta_measured;
output.eta_reference = eta_reference;
output.attitude_error = attitude_error;
output.omega_command_B = omega_command_B;
output.rate_error_B = rate_error;
output.tau_inner_B = tau_inner_B;
output.desired_wrench_increment = desired_wrench_increment;
output.delta_normalized = delta_normalized;
output.delta_physical = delta_physical;
output.linear_allocated_wrench = inner.effectiveness.G_physical*delta_physical;
output.saturated = any(abs(u_applied-u_unsaturated)>1e-12);
end
