function reference = generate_maneuver_reference(scenario,cfg,duration_s)
%GENERATE_MANEUVER_REFERENCE Figure-eight and spiral flat-output paths.
% The heading is psi=atan2(-v_x,v_y) because this body frame uses y_B, not
% x_B, as the forward axis.

arguments
    scenario (1,1) string {mustBeMember(scenario,["figure8","spiral"])}
    cfg struct
    duration_s (1,1) double {mustBePositive} = 30
end
Ts = cfg.predictor.sample_time;
time = (0:Ts:duration_s+cfg.predictor.horizon*Ts)';
sample_count = numel(time);
position = zeros(3,sample_count);
velocity = zeros(3,sample_count);
acceleration = zeros(3,sample_count);
jerk = zeros(3,sample_count);
heading = zeros(1,sample_count);
heading_rate = zeros(1,sample_count);
[position_zero,~,~,~] = base_outputs(0,scenario);
for sample = 1:sample_count
    [tau,dtau,ddtau,dddtau] = virtual_time(time(sample),3.0);
    [p_base,v_base,a_base,j_base] = base_outputs(tau,scenario);
    position(:,sample) = p_base-position_zero;
    velocity(:,sample) = v_base*dtau;
    acceleration(:,sample) = a_base*dtau^2+v_base*ddtau;
    jerk(:,sample) = j_base*dtau^3 ...
        +3*a_base*dtau*ddtau+v_base*dddtau;
    vx = velocity(1,sample);
    vy = velocity(2,sample);
    speed_squared = vx^2+vy^2;
    if speed_squared>1e-6
        heading(sample) = atan2(-vx,vy);
        heading_rate(sample) = (vx*acceleration(2,sample) ...
            -vy*acceleration(1,sample))/speed_squared;
    elseif sample>1
        heading(sample) = heading(sample-1);
        heading_rate(sample) = 0;
    end
end
% At the figure-eight start the horizontal tangent is undefined because
% the virtual-time law gives zero speed at the first sample.  Fill the
% undefined prefix with the first defined tangent limit before unwrapping;
% this prevents an artificial 135-deg heading chase without changing the
% translational flat outputs.
first_defined = find((velocity(1,:).^2 + velocity(2,:).^2) > 1e-6,1,'first');
if ~isempty(first_defined) && first_defined > 1
    heading(1:first_defined-1) = heading(first_defined);
    heading_rate(1:first_defined-1) = heading_rate(first_defined);
end
heading = unwrap(heading);
heading_unwrapped = heading;
% The tangent heading is undefined at the figure-eight start (v_x=v_y=0),
% and the first defined tangent can therefore differ by 135 deg from the
% initial convention.  Enforce the Section-IV-B yaw-rate limit sample by
% sample.  This produces a fixed-heading transition at the kink followed by
% the fastest admissible blend; it does not alter the translational flat path.
if isfield(cfg,'reference') && isfield(cfg.reference,'Omega_max_radps')
    omega_max = cfg.reference.Omega_max_radps;
else
    omega_max = 2.0;
end
max_heading_step = omega_max*Ts;
heading_limited = heading_unwrapped;
for sample = 2:sample_count
    delta = heading_unwrapped(sample)-heading_limited(sample-1);
    delta = max(-max_heading_step,min(max_heading_step,delta));
    heading_limited(sample) = heading_limited(sample-1)+delta;
end
heading_rate_limited = zeros(size(heading_limited));
if sample_count > 1
    heading_rate_limited(1) = (heading_limited(2)-heading_limited(1))/Ts;
    heading_rate_limited(2:end-1) = ...
        (heading_limited(3:end)-heading_limited(1:end-2))/(2*Ts);
    heading_rate_limited(end) = ...
        (heading_limited(end)-heading_limited(end-1))/Ts;
end
reference = flat_outputs_to_reference(time,position,velocity, ...
    acceleration,jerk,heading_limited,heading_rate_limited,cfg.plant.gravity);
reference.scenario = char(scenario);
reference.source = 'Analytic position law; y_B-forward heading; rate-limited heading transition';
reference.control_time = time;
reference.control_state = reference.state;
reference.control_acceleration = reference.acceleration;
reference.control_heading = reference.heading;
reference.heading_raw_unwrapped = heading_unwrapped;
reference.heading_rate_raw = heading_rate;
reference.heading_rate_limit_radps = omega_max;
reference.heading_transition = 'unwrap + sample-wise Omega_max limit; fixed initial heading at the zero-speed kink';
reference.simulation_duration_s = duration_s;
end

function [tau,dtau,ddtau,dddtau] = virtual_time(t,Tup)
if t<=Tup
    tau = 0.5*t-(Tup/(2*pi))*sin(pi*t/Tup);
    dtau = 0.5*(1-cos(pi*t/Tup));
    ddtau = (pi/(2*Tup))*sin(pi*t/Tup);
    dddtau = (pi^2/(2*Tup^2))*cos(pi*t/Tup);
else
    tau = t-Tup/2;
    dtau = 1;
    ddtau = 0;
    dddtau = 0;
end
end

function [position,velocity,acceleration,jerk] = base_outputs(tau,scenario)
switch scenario
    case "figure8"
        radius = 6;
        position = [radius*sin(tau/3); ...
            -radius*sin(tau/3)*cos(tau/3);tau];
        velocity = [(radius/3)*cos(tau/3); ...
            -(radius/3)*(cos(tau/3)^2-sin(tau/3)^2);1];
        acceleration = [-(radius/9)*sin(tau/3); ...
            (4*radius/9)*sin(tau/3)*cos(tau/3);0];
        jerk = [-(radius/27)*cos(tau/3); ...
            (4*radius/27)*(cos(tau/3)^2-sin(tau/3)^2);0];
    case "spiral"
        radius = 3.0;
        angular_rate = 0.6;
        vertical_speed = 0.2;
        initial_height = 2.0;
        position = [radius*cos(angular_rate*tau); ...
            radius*sin(angular_rate*tau); ...
            initial_height+vertical_speed*tau];
        velocity = [-radius*angular_rate*sin(angular_rate*tau); ...
            radius*angular_rate*cos(angular_rate*tau);vertical_speed];
        acceleration = [-radius*angular_rate^2*cos(angular_rate*tau); ...
            -radius*angular_rate^2*sin(angular_rate*tau);0];
        jerk = [radius*angular_rate^3*sin(angular_rate*tau); ...
            -radius*angular_rate^3*cos(angular_rate*tau);0];
end
end
