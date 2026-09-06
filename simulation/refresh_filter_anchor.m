function [filter,x_bar,event] = refresh_filter_anchor( ...
    cfg,filter,x_bar,step,time,settings,controller_name)
%REFRESH_FILTER_ANCHOR Follow the SO(3) log chart when needed.
%   The new filter is deliberately rebuilt by the existing initializer from
%   the chronological raw history.  No tangent-state hand transform is
%   introduced here.
if nargin<7 || isempty(controller_name)
    controller_name = "";
end
pid_route = strcmpi(string(controller_name),"PID");
event = struct('step',step,'time_s',time,'theta_before_rad',NaN, ...
    'theta_after_rad',NaN,'R0_old_euler',nan(3,1), ...
    'R0_new_euler',nan(3,1),'continuity_residual_rad',NaN, ...
    'B2_residual_rad',NaN);
if ~settings.enabled || ~strcmpi(filter.mode,'double_notch')
    return
end
R0_old = filter.reference_rotation;
R_current = rotation_body_to_global(x_bar(7:9));
theta_before = norm(so3_log_vector_local(R0_old'*R_current));
event.theta_before_rad = theta_before;
if theta_before <= settings.threshold_rad
    event = struct([]);
    return
end
assert(isfield(filter,'raw_buffer') && isfield(filter,'next_index'), ...
    'Re-anchor requires a rolling raw filter buffer.');
% The double-notch initializer stores the causal history in raw_buffer
% (initialize_wingbeat_state_filter.m, line 73).  next_index is the next
% write position, so it is also the oldest sample; read the same columns
% oldest-to-newest before replaying the history through the initializer.
raw_buffer = filter.raw_buffer(1:12,:);
N = size(raw_buffer,2);
indices = mod((filter.next_index:filter.next_index+N-1)-1,N)+1;
history = raw_buffer(:,indices);
new_filter = initialize_wingbeat_state_filter(cfg,history,filter.mode,R_current);
x_before = x_bar;
x_after = new_filter.x_bar;
continuity = norm(x_after(7:9)-x_before(7:9));
event.theta_after_rad = norm(so3_log_vector_local( ...
    new_filter.reference_rotation'*rotation_body_to_global(x_after(7:9))));
event.R0_old_euler = rotation_to_zyx(R0_old);
event.R0_new_euler = rotation_to_zyx(R_current);
event.continuity_residual_rad = continuity;
event.B2_residual_rad = continuity;
if continuity >= settings.continuity_tol_rad && ~pid_route
    error('filter_anchor:reanchorContinuity', ...
        ['Re-anchor continuity residual %.17g rad exceeds %.17g rad ', ...
         'at step %d (t=%.17g s).'],continuity, ...
         settings.continuity_tol_rad,step,time);
end
filter = new_filter;
x_bar = x_after;
end

function v = so3_log_vector_local(R)
[U,~,V] = svd(R); s = sign(det(U*V')); if s==0, s=1; end
R = U*diag([1,1,s])*V'; c = min(1,max(-1,(trace(R)-1)/2)); th = acos(c);
sk = [R(3,2)-R(2,3);R(1,3)-R(3,1);R(2,1)-R(1,2)];
if th<1e-10
    v = 0.5*sk;
elseif pi-th<1e-7
    [Ve,De] = eig((R+eye(3))/2); [~,i] = max(real(diag(De)));
    ax = real(Ve(:,i)); v = th*ax/max(norm(ax),eps);
else
    v = th/(2*sin(th))*sk;
end
end
