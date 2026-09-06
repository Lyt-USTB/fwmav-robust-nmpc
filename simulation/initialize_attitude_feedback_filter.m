function filter = initialize_attitude_feedback_filter(mode,h,attitude_history,centres_Hz,Q,axes_mask)
%INITIALIZE_ATTITUDE_FEEDBACK_FILTER Fixed SO(3)-local attitude feedback filter.
%   This filter is separate from the rate-feedback filter.  Filtering runs
%   on the local rotation-vector coordinates about the first settling
%   attitude and is then mapped back to SO(3).  The two notch sections sit
%   at f* and 2f*.

if nargin < 1 || strlength(string(mode)) == 0
    mode = "none";
end
mode = lower(string(mode));
if mode == "none"
    filter = struct('enabled',false,'mode','none');
    return
end
assert(mode == "double_notch_so3", ...
    'Unsupported attitude-feedback filter mode: %s',mode);
assert(isscalar(h) && isfinite(h) && h>0,'Sample time must be positive.');
history = double(attitude_history);
if size(history,1) >= 14
    history = history(7:9,:);
else
    assert(size(history,1) == 3,'Attitude history must be 3-by-N or 14-by-N.');
end
assert(~isempty(history) && all(isfinite(history(:))), ...
    'Attitude history must be finite and nonempty.');
centres = double(centres_Hz(:));
assert(numel(centres)==2 && all(isfinite(centres)) && all(centres>0) && ...
    all(centres < 0.5/h),'Notch centers must lie below Nyquist.');
assert(isscalar(Q) && isfinite(Q) && Q>0,'Notch Q must be positive.');
axes_mask = logical(axes_mask(:));
assert(numel(axes_mask)==3,'Attitude filter axis mask must have three entries.');

R0 = rotation_body_to_global(history(:,1));
Z = zeros(3,size(history,2));
for k = 1:size(history,2)
    Z(:,k) = so3_log_local(R0'*rotation_body_to_global(history(:,k)));
end

% Prewarm the biquads with the physical settling-period endpoint.  This
% avoids an artificial zero-history transient at the first control sample.
warm = max(1000,round(0.5/h));
Zp = [repmat(Z(:,1),1,warm),Z];
section = repmat(struct('b0',0,'b1',0,'b2',0,'a1',0,'a2',0, ...
    'x1',zeros(3,1),'x2',zeros(3,1),'y1',zeros(3,1),'y2',zeros(3,1)),2,1);
for s = 1:2
    [section(s).b0,section(s).b1,section(s).b2,section(s).a1,section(s).a2] = ...
        bilinear_notch_local(centres(s),Q,h);
    section(s).x1 = Zp(:,1); section(s).x2 = Zp(:,1);
    section(s).y1 = Zp(:,1); section(s).y2 = Zp(:,1);
    for k = 1:size(Zp,2)
        [Zp(:,k),section(s)] = notch_step_local(Zp(:,k),section(s));
    end
end

filter = struct('enabled',true,'mode','double_notch_so3', ...
    'sample_time_s',h,'centres_Hz',centres,'Q',Q, ...
    'reference_rotation',R0,'sections',section,'axes_mask',axes_mask, ...
    'samples_received',size(history,2),'last_input_eta',history(:,end), ...
    'last_output_eta',rotation_to_zyx(R0*so3_exp_local(Zp(:,end))), ...
    'output_eta',rotation_to_zyx(R0*so3_exp_local(Zp(:,end))));
end

function [b0,b1,b2,a1,a2] = bilinear_notch_local(f0,Q,h)
K = 2/h;
w0 = K*tan(pi*f0*h);
d = w0/Q;
a0 = K^2+d*K+w0^2;
b0 = (K^2+w0^2)/a0;
b1 = 2*(w0^2-K^2)/a0;
b2 = b0;
a1 = b1;
a2 = (K^2-d*K+w0^2)/a0;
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
