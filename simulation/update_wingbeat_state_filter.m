function [filter,x_bar] = update_wingbeat_state_filter( ...
    filter,x_raw,frequency_pair)
%UPDATE_WINGBEAT_STATE_FILTER Append one raw 0.5-ms sample.

assert(numel(x_raw)>=12);
if nargin<3
    frequency_pair = [];
end
if strcmpi(filter.mode,'comb_pair')
    if ~isempty(frequency_pair)
        filter = set_wingbeat_comb_frequency(filter,frequency_pair);
    end
    position = filter.next_index;
    filter.raw_buffer(:,position) = x_raw(1:12);
    filter.raw_rotation_buffer(:,:,position) = rotation_body_to_global( ...
        x_raw(7:9));
    previous_left = ring_position_local(position-filter.delay_left, ...
        filter.capacity);
    filter.stage1_buffer(:,position) = 0.5*( ...
        filter.raw_buffer(:,position)+filter.raw_buffer(:,previous_left));
    filter.stage1_rotation_buffer(:,:,position) = so3_midpoint( ...
        filter.raw_rotation_buffer(:,:,position), ...
        filter.raw_rotation_buffer(:,:,previous_left));
    [x_bar,filter.diagnostic] = comb_output_local(filter,position);
    filter.next_index = mod(position,filter.capacity)+1;
    filter.samples_received = filter.samples_received+1;
    filter.x_bar = x_bar;
    return
end
if strcmpi(filter.mode,'double_notch')
    % Maintain the raw rolling history with the same ring-buffer contract
    % as the other causal filters.  Re-anchoring the SO(3) tangent frame
    % replays this history.
    if isfield(filter,'raw_buffer')
        position = filter.next_index;
        filter.raw_buffer(:,position) = x_raw(1:12);
        filter.next_index = mod(position,filter.window_samples)+1;
    end
    z = zeros(12,1);
    z([1:6,10:12]) = x_raw([1:6,10:12]);
    z(7:9) = so3_log_vector_local_update(filter.reference_rotation' * ...
        rotation_body_to_global(x_raw(7:9)));
    for s = 1:numel(filter.sections)
        [z,filter.sections(s)] = double_notch_section_step_update(z,filter.sections(s));
    end
    x_bar = z;
    x_bar(7:9) = rotation_to_zyx(filter.reference_rotation * ...
        so3_exp_matrix_local_update(z(7:9)));
    filter.samples_received = filter.samples_received+1;
    filter.x_bar = x_bar;
    filter.diagnostic.sample_count = filter.samples_received;
    filter.diagnostic.rotation_matrix = rotation_body_to_global(x_bar(7:9));
    filter.diagnostic.orthogonality_error = norm( ...
        filter.diagnostic.rotation_matrix'*filter.diagnostic.rotation_matrix-eye(3),'fro');
    filter.diagnostic.determinant = det(filter.diagnostic.rotation_matrix);
    return
end
filter.buffer(:,filter.next_index) = x_raw(1:12);
filter.next_index = mod(filter.next_index,filter.window_samples)+1;
filter.samples_received = filter.samples_received+1;
[x_bar,filter.diagnostic] = wingbeat_average_state(filter.buffer);
filter.x_bar = x_bar;
end

function [output,section] = double_notch_section_step_update(input,section)
output = section.b0*input + section.b1*section.x1 + section.b2*section.x2 ...
    - section.a1*section.y1 - section.a2*section.y2;
section.x2 = section.x1; section.x1 = input;
section.y2 = section.y1; section.y1 = output;
end

function v = so3_log_vector_local_update(R)
[U,~,V]=svd(R); s=sign(det(U*V')); if s==0,s=1;end
R=U*diag([1,1,s])*V'; c=min(1,max(-1,(trace(R)-1)/2)); th=acos(c);
sk=[R(3,2)-R(2,3);R(1,3)-R(3,1);R(2,1)-R(1,2)];
if th<1e-10,v=0.5*sk; elseif pi-th<1e-7
 [Ve,De]=eig((R+eye(3))/2);[~,i]=max(real(diag(De)));ax=real(Ve(:,i));v=th*ax/max(norm(ax),eps);
else,v=th/(2*sin(th))*sk;end
end

function R=so3_exp_matrix_local_update(v)
th=norm(v);K=[0,-v(3),v(2);v(3),0,-v(1);-v(2),v(1),0];
if th<1e-12,R=eye(3)+K;return;end
K=K/th;R=eye(3)+sin(th)*K+(1-cos(th))*(K*K);
end

function filter = set_wingbeat_comb_frequency(filter,frequency_pair)
frequency_pair = double(frequency_pair(:));
assert(numel(frequency_pair)==2 && all(isfinite(frequency_pair)) ...
    && all(frequency_pair>0),'Command frequencies must be positive.');
new_left = max(1,round(1/(2*frequency_pair(1)*filter.sample_time)));
new_right = max(1,round(1/(2*frequency_pair(2)*filter.sample_time)));
if new_left==filter.delay_left && new_right==filter.delay_right
    filter.frequency_pair = frequency_pair;
    return
end
filter.frequency_pair = frequency_pair;
filter.delay_left = new_left;
filter.delay_right = new_right;
% Keep previously emitted first-stage samples causal.  A changing command
% frequency changes the delay used for the new sample only; retroactively
% recomputing the stored y1 history would create a nonphysical jump in the
% second comb stage.
end

function [x_bar,diagnostic] = comb_output_local(filter,position)
previous = ring_position_local(position-filter.delay_right,filter.capacity);
x_bar = zeros(12,1);
x_bar([1:6,10:12]) = 0.5*( ...
    filter.stage1_buffer([1:6,10:12],position)+ ...
    filter.stage1_buffer([1:6,10:12],previous));
R_bar = so3_midpoint(filter.stage1_rotation_buffer(:,:,position), ...
    filter.stage1_rotation_buffer(:,:,previous));
x_bar(7:9) = rotation_to_zyx(R_bar);
diagnostic = struct('sample_count',filter.samples_received, ...
    'rotation_matrix',R_bar, ...
    'orthogonality_error',norm(R_bar'*R_bar-eye(3),'fro'), ...
    'determinant',det(R_bar),'filter_mode','comb_pair', ...
    'frequency_pair_Hz',filter.frequency_pair,'N_L',filter.delay_left, ...
    'N_R',filter.delay_right, ...
    'group_delay_samples',(filter.delay_left+filter.delay_right)/2);
end

function position = ring_position_local(position,capacity)
position = mod(position-1,capacity)+1;
end
