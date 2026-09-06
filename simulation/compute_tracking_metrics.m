function metrics = compute_tracking_metrics(result)
%COMPUTE_TRACKING_METRICS Tracking metrics of one closed-loop run.
%
% The metric state is the recorded 152-point cycle-average state when it is
% available. All recorded samples, including the final sample, are used.
% Attitude error is the geodesic norm of log(R_ref' * R_avg), rather than an
% Euler-angle surrogate.

arguments
    result (1,1) struct
end

assert(isfield(result,'reference_state'), 'Result has no reference_state.');
ref = double(result.reference_state);
if isfield(result,'averaged_state') && isequal(size(result.averaged_state),size(ref))
    avg = double(result.averaged_state);
    state_source = "averaged_state";
elseif isfield(result,'state') && size(result.state,1) >= 12
    n = min(size(result.state,2),size(ref,2));
    avg = double(result.state(1:12,1:n));
    ref = ref(:,1:n);
    state_source = "state(1:12,:)";
else
    error('Result has neither a matching averaged_state nor a 12-state state.');
end
assert(size(avg,1) >= 12 && size(ref,1) >= 12, 'Tracking states must have 12 rows.');
n = min(size(avg,2),size(ref,2));
avg = avg(1:12,1:n);
ref = ref(1:12,1:n);
assert(n >= 1 && all(isfinite(avg(:))) && all(isfinite(ref(:))), ...
    'Canonical metrics require finite recorded samples (including the final sample).');

position_error = avg(1:3,:) - ref(1:3,:);
position_norm = vecnorm(position_error,2,1);
attitude_log = zeros(3,n);
tilt = zeros(1,n);
for k = 1:n
    R_avg = rotation_body_to_global(avg(7:9,k));
    R_ref = rotation_body_to_global(ref(7:9,k));
    R_err = R_ref.' * R_avg;
    attitude_log(:,k) = so3_log_vector(R_err);
    tilt(k) = acos(max(-1,min(1,R_avg(3,3))));
end

euler_rp = avg(7:8,:) - ref(7:8,:);
heading_error = atan2(sin(avg(9,:) - ref(9,:)), cos(avg(9,:) - ref(9,:)));

metrics = struct();
metrics.state_source = char(state_source);
metrics.sample_count = n;
metrics.position_error_m = position_error;
metrics.position_error_norm_m = position_norm;
metrics.attitude_log_error_rad = attitude_log;
metrics.heading_error_rad = heading_error;
metrics.tilt_rad = tilt;
metrics.position_rmse_m = sqrt(mean(position_norm.^2));
metrics.position_max_m = max(position_norm);
metrics.attitude_rmse_rad = sqrt(mean(sum(attitude_log.^2,1)));
metrics.attitude_rmse_deg = rad2deg(metrics.attitude_rmse_rad);
metrics.rollpitch_rmse_deg = rad2deg(sqrt(mean(sum(euler_rp.^2,1))));
metrics.heading_rmse_rad = sqrt(mean(heading_error.^2));
metrics.heading_rmse_deg = rad2deg(metrics.heading_rmse_rad);
metrics.max_tilt_rad = max(tilt);
metrics.max_tilt_deg = rad2deg(metrics.max_tilt_rad);
end

function v = so3_log_vector(R)
% Stable logarithm map for a proper 3-by-3 rotation matrix.
R = project_so3(R);
ct = max(-1,min(1,(trace(R)-1)/2));
theta = acos(ct);
if theta < 1e-8
    v = 0.5*[R(3,2)-R(2,3); R(1,3)-R(3,1); R(2,1)-R(1,2)];
elseif pi-theta < 1e-6
    [~,i] = max(diag(R));
    den = sqrt(max(0,(R(i,i)+1)/2));
    if i == 1
        axis = [den; (R(1,2)+R(2,1))/(4*max(den,eps)); (R(1,3)+R(3,1))/(4*max(den,eps))];
    elseif i == 2
        axis = [(R(1,2)+R(2,1))/(4*max(den,eps)); den; (R(2,3)+R(3,2))/(4*max(den,eps))];
    else
        axis = [(R(1,3)+R(3,1))/(4*max(den,eps)); (R(2,3)+R(3,2))/(4*max(den,eps)); den];
    end
    axis = axis/max(norm(axis),eps);
    v = theta*axis;
else
    v = theta/(2*sin(theta))*[R(3,2)-R(2,3); R(1,3)-R(3,1); R(2,1)-R(1,2)];
end
end

function R = project_so3(R)
[U,~,V] = svd(R);
R = U*diag([1,1,det(U*V.')])*V.';
end
