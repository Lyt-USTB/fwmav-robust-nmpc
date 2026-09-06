function [eta_output,filter] = attitude_feedback_filter_step(eta_input,filter)
%ATTITUDE_FEEDBACK_FILTER_STEP Apply the fixed SO(3)-local double notch.

eta_input = double(eta_input(:));
assert(numel(eta_input)==3 && all(isfinite(eta_input)), ...
    'Attitude input must be a finite 3-vector.');
assert(isfield(filter,'enabled') && filter.enabled && ...
    strcmpi(filter.mode,'double_notch_so3'), ...
    'Attitude feedback filter is not enabled.');
z_input = so3_log_local(filter.reference_rotation' * ...
    rotation_body_to_global(eta_input));
z_output = z_input;
for s = 1:numel(filter.sections)
    [z_output,filter.sections(s)] = notch_step_local(z_output,filter.sections(s));
end
z_feedback = z_input;
z_feedback(filter.axes_mask) = z_output(filter.axes_mask);
eta_output = rotation_to_zyx(filter.reference_rotation*so3_exp_local(z_feedback));
filter.samples_received = filter.samples_received+1;
filter.last_input_eta = eta_input;
filter.last_output_eta = eta_output;
filter.output_eta = eta_output;
end

function [output,section] = notch_step_local(input,section)
output = section.b0*input + section.b1*section.x1 + section.b2*section.x2 ...
    - section.a1*section.y1 - section.a2*section.y2;
section.x2 = section.x1;
section.x1 = input;
section.y2 = section.y1;
section.y1 = output;
end

function v = so3_log_local(R)
[U,~,V] = svd(R);
s = sign(det(U*V'));
if s==0, s=1; end
R = U*diag([1,1,s])*V';
c = min(1,max(-1,(trace(R)-1)/2));
theta = acos(c);
sk = [R(3,2)-R(2,3); R(1,3)-R(3,1); R(2,1)-R(1,2)];
if theta < 1e-10
    v = 0.5*sk;
elseif pi-theta < 1e-7
    [Ve,De] = eig((R+eye(3))/2);
    [~,idx] = max(real(diag(De)));
    axis = real(Ve(:,idx));
    v = theta*axis/max(norm(axis),eps);
else
    v = theta/(2*sin(theta))*sk;
end
end

function R = so3_exp_local(v)
theta = norm(v);
K = [0,-v(3),v(2); v(3),0,-v(1); -v(2),v(1),0];
if theta < 1e-12
    R = eye(3)+K;
    return
end
K = K/theta;
R = eye(3)+sin(theta)*K+(1-cos(theta))*(K*K);
end
