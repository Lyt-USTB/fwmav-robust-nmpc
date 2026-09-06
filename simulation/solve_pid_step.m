function output = solve_pid_step(controller,x,reference,pid_state)
%SOLVE_PID_STEP One 20-Hz three-level physical PID update.
%   The input state is the common 20-Hz double-notch cycle-average state.
%   The only controller states are the position and attitude integrals.

arguments
    controller (1,1) struct
    x double
    reference (1,1) struct
    pid_state struct = struct
end

cfg = controller.cfg;
Ts = double(cfg.predictor.sample_time);
assert(abs(Ts-0.05)<=1e-12, ...
    'PID requires the 50-ms control period.');
x = double(x(:));
x_ref = double(reference.state(:));
assert(numel(x)>=12 && all(isfinite(x(1:12))), ...
    'PID measured state must contain twelve finite components.');
assert(numel(x_ref)>=12 && all(isfinite(x_ref(1:12))), ...
    'PID reference must contain twelve finite components.');
assert(isfield(reference,'acceleration') && ...
    numel(reference.acceleration)>=3 && ...
    all(isfinite(reference.acceleration(1:3))), ...
    'PID reference acceleration is required.');
if isfield(reference,'heading') && isscalar(reference.heading) && ...
        isfinite(reference.heading)
    heading = double(reference.heading);
else
    heading = double(x_ref(9));
end

if ~isfield(pid_state,'initialized') || ~logical(pid_state.initialized)
    pid_state = struct('position_integral',zeros(3,1), ...
        'attitude_integral',zeros(3,1),'initialized',true);
else
    pid_state.position_integral = double(pid_state.position_integral(:));
    pid_state.attitude_integral = double(pid_state.attitude_integral(:));
    assert(numel(pid_state.position_integral)==3 && ...
        numel(pid_state.attitude_integral)==3 && ...
        all(isfinite(pid_state.position_integral)) && ...
        all(isfinite(pid_state.attitude_integral)), ...
        'PID integral state is invalid.');
end

% ----------------------------- position -----------------------------
position_error = x_ref(1:3)-x(1:3);
velocity_error = x_ref(4:6)-x(4:6);
pid_state.position_integral = saturate_integral( ...
    pid_state.position_integral+Ts*position_error, ...
    controller.integral_limit.position);
acceleration_command = double(reference.acceleration(1:3)) + ...
    controller.position.Kp*position_error + ...
    controller.position.Kd*velocity_error + ...
    controller.position.Ki*pid_state.position_integral;

% ----------------------- acceleration to attitude --------------------
gravity = double(cfg.plant.gravity);
a_r = acceleration_command + gravity*[0;0;1];
thrust_specific = norm(a_r);
assert(isfinite(thrust_specific) && thrust_specific>0, ...
    'Desired thrust vector has zero or non-finite magnitude.');
z_b = a_r/thrust_specific;
y_heading = [-sin(heading);cos(heading);0];
x_b_unscaled = cross(y_heading,z_b);
x_b_norm = norm(x_b_unscaled);
assert(isfinite(x_b_norm) && x_b_norm>0, ...
    'Desired heading and thrust vector are collinear.');
x_b = x_b_unscaled/x_b_norm;
y_b = cross(z_b,x_b);
R_desired = [x_b,y_b,z_b];

% ------------------------------ attitude -----------------------------
R = rotation_body_to_global(x(7:9));
rotation_error_matrix = 0.5*(R_desired'*R-R'*R_desired);
rotation_error = [rotation_error_matrix(3,2); ...
                  rotation_error_matrix(1,3); ...
                  rotation_error_matrix(2,1)];
omega_desired_current = R'*R_desired*x_ref(10:12);
omega_error = x(10:12)-omega_desired_current;
pid_state.attitude_integral = saturate_integral( ...
    pid_state.attitude_integral+Ts*rotation_error, ...
    controller.integral_limit.attitude);
torque_command_B = -controller.attitude.Kp*rotation_error ...
                   -controller.attitude.Kd*omega_error ...
                   -controller.attitude.Ki*pid_state.attitude_integral;

% -------------------------- physical allocation ---------------------
mass = double(cfg.plant.mass);
target_output = [mass*thrust_specific;torque_command_B];
physical_command = controller.input_trim + ...
    controller.allocation_pseudoinverse*(target_output-controller.output_trim);
u_raw = double(physical_command(:));
u_applied = min(double(cfg.input.upper(:)), ...
    max(double(cfg.input.lower(:)),u_raw));

% The runner's common diagnostics retain measured-rate names, but no extra
% rate controller or filter is evaluated on this path.
output.u_raw = u_raw;
output.u_applied = u_applied;
output.physical_command = u_raw;
output.physical_applied = u_applied;
output.target_output = target_output;
output.acceleration_command = acceleration_command;
output.thrust_specific = thrust_specific;
output.rotation_error = rotation_error;
output.omega_error = omega_error;
output.torque_command_B = torque_command_B;
output.pid_state = pid_state;
output.saturated = any(abs(u_applied-u_raw)>1e-12);
output.converged = all(isfinite(u_applied)) && all(isfinite(target_output));

% Controller-specific fields used by the shared logging schema.
output.position_error = position_error;
output.velocity_error = velocity_error;
output.position_integral = pid_state.position_integral;
output.attitude_integral = pid_state.attitude_integral;
output.R_desired = R_desired;
output.a_r = a_r;
output.omega_desired_current = omega_desired_current;
output.attitude_error_deg = rad2deg(rotation_error);
output.attitude_error_rate_degps = zeros(3,1);
output.attitude_rate_setpoint_degps = rad2deg(omega_desired_current);
output.rate_filter_output_radps = x(10:12);
output.rate_error_degps = rad2deg(omega_error);
output.thrust_command_N = target_output(1);
output.filter_sample_time_s = Ts;
output.filter_substeps = 1;
output.axis_order = '[x_B,y_B,z_B]=[pitch,roll,yaw]';
output.pid_structure = 'three_level_position_attitude_torque';
end

function value = saturate_integral(value,limit)
value = double(value(:));
limit = abs(double(limit(:)));
assert(numel(value)==3 && numel(limit)==3 && ...
    all(isfinite(value)) && all(isfinite(limit)) && all(limit>=0), ...
    'PID integral limits must be finite nonnegative three-vectors.');
value = min(limit,max(-limit,value));
end
