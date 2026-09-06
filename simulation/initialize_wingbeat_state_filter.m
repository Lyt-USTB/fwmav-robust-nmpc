function filter = initialize_wingbeat_state_filter(cfg,state_history,mode,reference_rotation_override)
%INITIALIZE_WINGBEAT_STATE_FILTER Initialize the outer-state preprocessor.
%
% The default is a frequency-matched two-stage comb filter whose delays are
% updated from the commanded left and right frequencies at every outer
% control step.  A plain rectangular window is also available.

assert(size(state_history,1)>=12 && ~isempty(state_history));
if nargin<3 || strlength(string(mode))==0
    if isfield(cfg.outer_state_average,'filter_mode')
        mode = cfg.outer_state_average.filter_mode;
    else
        mode = 'rectangular';
    end
end
if nargin<4
    reference_rotation_override = [];
end
mode = lower(char(string(mode)));
switch mode
    case {'rectangular','fixed_rectangular'}
        filter = initialize_rectangular_filter(cfg,state_history);
    case {'comb_pair','frequency_matched_comb'}
        filter = initialize_comb_pair_filter(cfg,state_history);
    case {'double_notch','fixed_double_notch','notch_fstar_2fstar'}
        filter = initialize_fixed_double_notch_filter(cfg,state_history,reference_rotation_override);
    otherwise
        error('initialize_wingbeat_state_filter:mode', ...
            'Unknown state filter mode: %s',mode);
end
end

function filter = initialize_fixed_double_notch_filter(cfg,state_history,reference_rotation_override)
% Fixed outer-state cascade.  The default window is 152 samples.
state_history = state_history(1:12,:);
h = cfg.plant.integration_step;
centres = [13.1396393044225; 2*13.1396393044225];
Q = 1;
if isempty(reference_rotation_override)
    R0 = rotation_body_to_global(state_history(7:9,1));
else
    R0 = double(reference_rotation_override);
    assert(isequal(size(R0),[3 3]) && all(isfinite(R0),'all'), ...
        'reference_rotation_override must be a finite 3-by-3 matrix.');
end
Z = zeros(12,size(state_history,2));
Z([1:6,10:12],:) = state_history([1:6,10:12],:);
for k = 1:size(state_history,2)
    Z(7:9,k) = so3_log_vector_local(R0'*rotation_body_to_global( ...
        state_history(7:9,k)));
end
warm = max(1000,round(0.5/h));
Zp = [repmat(Z(:,1),1,warm),Z];
section = repmat(struct('b0',0,'b1',0,'b2',0,'a1',0,'a2',0, ...
    'x1',zeros(12,1),'x2',zeros(12,1),'y1',zeros(12,1), ...
    'y2',zeros(12,1)),2,1);
for s = 1:2
    [section(s).b0,section(s).b1,section(s).b2,section(s).a1, ...
        section(s).a2] = bilinear_notch_coefficients_local(centres(s),Q,h);
    section(s).x1 = Zp(:,1); section(s).x2 = Zp(:,1);
    section(s).y1 = Zp(:,1); section(s).y2 = Zp(:,1);
    for k = 1:size(Zp,2)
        [Zp(:,k),section(s)] = double_notch_section_step_local( ...
            Zp(:,k),section(s));
    end
end
filter = struct('mode','double_notch','sample_time',h, ...
    'centres_Hz',centres,'Q',Q,'reference_rotation',R0, ...
    'sections',section,'samples_received',size(state_history,2), ...
    'window_samples',cfg.outer_state_average.window_samples, ...
    'raw_buffer',state_history(:,max(1,end-cfg.outer_state_average.window_samples+1):end), ...
    'next_index',1, ...
    'x_bar',zeros(12,1),'diagnostic',struct);
filter.x_bar = double_notch_reconstruct_local(Zp(:,end),R0);
% Keep the same chronological raw-history contract the comb and rectangular
% filters use.  Re-anchoring replays this history through the initialiser
% rather than transforming the tangent state by hand.
if size(filter.raw_buffer,2) < filter.window_samples
    filter.raw_buffer = [repmat(filter.raw_buffer(:,1),1, ...
        filter.window_samples-size(filter.raw_buffer,2)),filter.raw_buffer];
end
filter.diagnostic = struct('sample_count',filter.samples_received, ...
    'rotation_matrix',rotation_body_to_global(filter.x_bar(7:9)), ...
    'orthogonality_error',0,'determinant',1,'filter_mode','double_notch', ...
    'centres_Hz',centres,'Q',Q);
end

function [output,section] = double_notch_section_step_local(input,section)
output = section.b0*input + section.b1*section.x1 + section.b2*section.x2 ...
    - section.a1*section.y1 - section.a2*section.y2;
section.x2 = section.x1; section.x1 = input;
section.y2 = section.y1; section.y1 = output;
end

function [b0,b1,b2,a1,a2] = bilinear_notch_coefficients_local(f0,Q,h)
K = 2/h; w0 = K*tan(pi*f0*h); d = w0/Q;
a0 = K^2+d*K+w0^2;
b0 = (K^2+w0^2)/a0; b1 = 2*(w0^2-K^2)/a0; b2 = b0;
a1 = b1; a2 = (K^2-d*K+w0^2)/a0;
end

function x_bar = double_notch_reconstruct_local(z,R0)
x_bar = z;
x_bar(7:9) = rotation_to_zyx(R0*so3_exp_matrix_local(z(7:9)));
end

function v = so3_log_vector_local(R)
[U,~,V] = svd(R); s = sign(det(U*V')); if s==0, s=1; end
R = U*diag([1,1,s])*V'; c = min(1,max(-1,(trace(R)-1)/2)); th = acos(c);
sk = [R(3,2)-R(2,3);R(1,3)-R(3,1);R(2,1)-R(1,2)];
if th<1e-10, v=0.5*sk;
elseif pi-th<1e-7
    [Ve,De]=eig((R+eye(3))/2); [~,i]=max(real(diag(De)));
    ax=real(Ve(:,i)); v=th*ax/max(norm(ax),eps);
else, v=th/(2*sin(th))*sk; end
end

function R = so3_exp_matrix_local(v)
th=norm(v); K=[0,-v(3),v(2);v(3),0,-v(1);-v(2),v(1),0];
if th<1e-12, R=eye(3)+K; return; end
K=K/th; R=eye(3)+sin(th)*K+(1-cos(th))*(K*K);
end

function filter = initialize_rectangular_filter(cfg,state_history)
window_samples = cfg.outer_state_average.window_samples;
state_history = state_history(1:12,:);
if size(state_history,2)>=window_samples
    buffer = state_history(:,end-window_samples+1:end);
else
    leading = repmat(state_history(:,1),1, ...
        window_samples-size(state_history,2));
    buffer = [leading,state_history];
end
filter.mode = 'rectangular';
filter.window_samples = window_samples;
filter.buffer = buffer;
filter.next_index = 1;
filter.samples_received = size(state_history,2);
filter.frequency_pair = [NaN;NaN];
filter.delay_left = NaN;
filter.delay_right = NaN;
[filter.x_bar,filter.diagnostic] = wingbeat_average_state(buffer);
end

function filter = initialize_comb_pair_filter(cfg,state_history)
state_history = state_history(1:12,:);
h = cfg.plant.integration_step;
frequency_pair = cfg.input.exact_bem_trim(1:2);
if isfield(cfg.outer_state_average,'initial_frequency_pair')
    frequency_pair = cfg.outer_state_average.initial_frequency_pair(:);
end
frequency_pair = validate_frequency_pair(frequency_pair);
min_frequency = min(cfg.input.lower(1:2));
max_delay = ceil(1/(2*min_frequency*h));
capacity = max_delay+1;

% Fill a complete history with the periodic settling data when available;
% otherwise use the first sample as the physically neutral prefill.
raw_sequence = repmat(state_history(:,1),1,capacity);
copy_count = min(size(state_history,2),capacity);
raw_sequence(:,end-copy_count+1:end) = state_history(:,end-copy_count+1:end);
raw_rotation = zeros(3,3,capacity);
for k = 1:capacity
    raw_rotation(:,:,k) = rotation_body_to_global(raw_sequence(7:9,k));
end

filter.mode = 'comb_pair';
filter.sample_time = h;
filter.max_delay = max_delay;
filter.capacity = capacity;
filter.raw_buffer = raw_sequence;
filter.raw_rotation_buffer = raw_rotation;
filter.stage1_buffer = zeros(12,capacity);
filter.stage1_rotation_buffer = zeros(3,3,capacity);
filter.next_index = 1;
filter.samples_received = size(state_history,2);
filter.frequency_pair = frequency_pair;
filter.delay_left = comb_delay(frequency_pair(1),h);
filter.delay_right = comb_delay(frequency_pair(2),h);
filter = recompute_stage1_buffer(filter);
[filter.x_bar,filter.diagnostic] = comb_output_at( ...
    filter,filter.capacity,filter.delay_right);
filter.diagnostic.filter_mode = filter.mode;
end

function frequency_pair = validate_frequency_pair(frequency_pair)
frequency_pair = double(frequency_pair(:));
assert(numel(frequency_pair)==2 && all(isfinite(frequency_pair)) ...
    && all(frequency_pair>0),'Command frequencies must be positive.');
end

function delay = comb_delay(frequency,h)
delay = max(1,round(1/(2*double(frequency)*double(h))));
end

function filter = recompute_stage1_buffer(filter)
for position = 1:filter.capacity
    previous = ring_position(position-filter.delay_left,filter.capacity);
    filter.stage1_buffer(:,position) = 0.5*( ...
        filter.raw_buffer(:,position)+filter.raw_buffer(:,previous));
    filter.stage1_rotation_buffer(:,:,position) = so3_midpoint( ...
        filter.raw_rotation_buffer(:,:,position), ...
        filter.raw_rotation_buffer(:,:,previous));
end
end

function position = ring_position(position,capacity)
position = mod(position-1,capacity)+1;
end

function [x_bar,diagnostic] = comb_output_at(filter,position,delay_right)
previous = ring_position(position-delay_right,filter.capacity);
stage1_now = filter.stage1_buffer(:,position);
stage1_previous = filter.stage1_buffer(:,previous);
x_bar = zeros(12,1);
x_bar([1:6,10:12]) = 0.5*(stage1_now([1:6,10:12]) ...
    +stage1_previous([1:6,10:12]));
R_bar = so3_midpoint(filter.stage1_rotation_buffer(:,:,position), ...
    filter.stage1_rotation_buffer(:,:,previous));
x_bar(7:9) = rotation_to_zyx(R_bar);
diagnostic = struct;
diagnostic.sample_count = filter.samples_received;
diagnostic.rotation_matrix = R_bar;
diagnostic.orthogonality_error = norm(R_bar'*R_bar-eye(3),'fro');
diagnostic.determinant = det(R_bar);
diagnostic.filter_mode = 'comb_pair';
diagnostic.frequency_pair_Hz = filter.frequency_pair;
diagnostic.N_L = filter.delay_left;
diagnostic.N_R = filter.delay_right;
diagnostic.group_delay_samples = (filter.delay_left+filter.delay_right)/2;
end
