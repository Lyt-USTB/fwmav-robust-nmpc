function tr = evaluate_planner_trajectory(C,A,T,cfg,dense_time_step)
%EVALUATE_PLANNER_TRAJECTORY Dense physical-time samples.

total_duration = sum(T);
time = 0:dense_time_step:total_duration;
if total_duration-time(end) > 10*eps(max(total_duration,1))
    time(end+1) = total_duration;
else
    time(end) = total_duration;
end
n_time = numel(time);
segment_index = zeros(1,n_time);
position = zeros(3,n_time);
velocity = zeros(3,n_time);
acceleration = zeros(3,n_time);
jerk = zeros(3,n_time);
snap = zeros(3,n_time);
psi_polynomial = zeros(1,n_time);
psidot_polynomial = zeros(1,n_time);
psiddot_polynomial = zeros(1,n_time);
segment_edges = [0;cumsum(T(:))];

for segment = 1:cfg.n_segments
    if segment < cfg.n_segments
        selected = time >= segment_edges(segment) ...
            & time < segment_edges(segment+1);
    else
        selected = time >= segment_edges(segment) ...
            & time <= segment_edges(segment+1)+10*eps(total_duration);
    end
    s = (time(selected)-segment_edges(segment))/T(segment);
    s = min(max(s,0),1);
    segment_index(selected) = segment;
    position(:,selected) = evaluate_polynomial_segment( ...
        C(:,:,segment),T(segment),s,0);
    velocity(:,selected) = evaluate_polynomial_segment( ...
        C(:,:,segment),T(segment),s,1);
    acceleration(:,selected) = evaluate_polynomial_segment( ...
        C(:,:,segment),T(segment),s,2);
    jerk(:,selected) = evaluate_polynomial_segment( ...
        C(:,:,segment),T(segment),s,3);
    snap(:,selected) = evaluate_polynomial_segment( ...
        C(:,:,segment),T(segment),s,4);
    if cfg.include_heading_decision
        row = A(:,segment)';
        psi_polynomial(selected) = evaluate_polynomial_segment( ...
            row,T(segment),s,0);
        psidot_polynomial(selected) = evaluate_polynomial_segment( ...
            row,T(segment),s,1);
        psiddot_polynomial(selected) = evaluate_polynomial_segment( ...
            row,T(segment),s,2);
    end
end
assert(all(segment_index > 0),'Dense time grid contains an unassigned sample.');

if cfg.include_heading_decision
    psi = psi_polynomial;
    psidot = psidot_polynomial;
    psiddot = psiddot_polynomial;
    heading_diagnostics = struct;
else
    [psi,psidot,heading_diagnostics] = continuous_tangent_heading( ...
        time,velocity,acceleration,C,T,cfg);
    psiddot = gradient(psidot,time);
end

specific_force = acceleration+[0;0;cfg.gravity];
specific_force_norm = sqrt(sum(specific_force.^2,1));
tr.time = time;
tr.segment_index = segment_index;
tr.position = position;
tr.velocity = velocity;
tr.acceleration = acceleration;
tr.jerk = jerk;
tr.snap = snap;
tr.psi = psi;
tr.psidot = psidot;
tr.psiddot = psiddot;
tr.thrust = cfg.mass*specific_force_norm;
tr.tilt = atan2(hypot(specific_force(1,:),specific_force(2,:)), ...
    specific_force(3,:));
tr.heading_reference_y = [-sin(psi);cos(psi);zeros(size(psi))];
tr.heading_diagnostics = heading_diagnostics;
tr.horizontal_speed = hypot(velocity(1,:),velocity(2,:));
tr.vertical_speed = abs(velocity(3,:));
tr.total_speed = sqrt(sum(velocity.^2,1));
tr.horizontal_acceleration = hypot(acceleration(1,:),acceleration(2,:));
tr.vertical_acceleration = abs(acceleration(3,:));
tr.total_acceleration = sqrt(sum(acceleration.^2,1));
tr.jerk_norm = sqrt(sum(jerk.^2,1));
end

function [psi,psidot,diagnostics] = continuous_tangent_heading( ...
    time,velocity,acceleration,C,T,cfg)
horizontal_speed = hypot(velocity(1,:),velocity(2,:));
valid = horizontal_speed > cfg.heading_speed_epsilon;
psi = nan(size(time));
psi(valid) = unwrap(atan2(-velocity(1,valid),velocity(2,valid)));
[start_psi,start_rate,start_tangent,start_order] = tangent_heading_limit( ...
    C(:,:,1),T(1),0,+1,cfg.heading_speed_epsilon);
[end_psi,end_rate,end_tangent,end_order] = tangent_heading_limit( ...
    C(:,:,end),T(end),1,-1,cfg.heading_speed_epsilon);
anchor_indices = unique([1,find(valid),numel(time)],'stable');
anchor_psi = psi(anchor_indices);
anchor_psi(1) = start_psi;
anchor_psi(end) = end_psi;
anchor_psi = unwrap(anchor_psi);
psi = interp1(time(anchor_indices),anchor_psi,time,'linear');

psidot = nan(size(time));
psidot(valid) = (velocity(1,valid).*acceleration(2,valid) ...
    - velocity(2,valid).*acceleration(1,valid)) ...
    ./ horizontal_speed(valid).^2;
rate_indices = unique([1,find(valid),numel(time)],'stable');
rate_values = psidot(rate_indices);
rate_values(1) = start_rate;
rate_values(end) = end_rate;
psidot = interp1(time(rate_indices),rate_values,time,'linear');

diagnostics.valid_tangent_mask = valid;
diagnostics.start_tangent_xy = start_tangent;
diagnostics.end_tangent_xy = end_tangent;
diagnostics.start_derivative_order = start_order;
diagnostics.end_derivative_order = end_order;
end
