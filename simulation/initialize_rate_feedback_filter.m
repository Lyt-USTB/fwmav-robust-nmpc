function state = initialize_rate_feedback_filter(mode,sample_time_s, ...
    initial_value,frequency_Hz,Q,allow_above_nyquist)
%INITIALIZE_RATE_FEEDBACK_FILTER Initialize the fixed rate-feedback biquad.
%
% The notch option implements
%   H(s)=(s^2+w0^2)/(s^2+(w0/Q)s+w0^2)
% and is discretised once with the bilinear transform.  Its coefficients
% are fixed: the centre frequency and Q must not vary inside the plant
% loop.  A Butterworth option is available as well.

arguments
    mode (1,1) string
    sample_time_s (1,1) double {mustBePositive}
    initial_value (3,1) double = zeros(3,1)
    % Scalar for the notch and Butterworth modes; a 1-by-3 vector for the
    % axis-wise Butterworth mode.  Each switch branch below validates its
    % own form.
    frequency_Hz double = NaN
    Q (1,1) double = NaN
    allow_above_nyquist (1,1) logical = false
end

mode = lower(strtrim(mode));
switch mode
    case "none"
        state = struct('enabled',false,'mode','none');
    case "butterworth"
        % The 20-Hz PID discretization permits a cutoff at the
        % sampled Nyquist boundary (the bilinear coefficients remain finite).
        assert(isfinite(frequency_Hz) && frequency_Hz>0 && ...
            (allow_above_nyquist || frequency_Hz<=0.5/sample_time_s), ...
            'Butterworth cutoff must not exceed Nyquist.');
        state = initialize_butterworth_rate_filter( ...
            frequency_Hz,sample_time_s,initial_value,allow_above_nyquist);
        state.mode = 'butterworth';
    case "butterworth_axis"
        cutoff = double(frequency_Hz(:));
        assert(numel(cutoff)==3 && all(isfinite(cutoff)) && ...
            all(cutoff>0) && (allow_above_nyquist || ...
            all(cutoff<=0.5/sample_time_s)), ...
            'Axis Butterworth cutoffs must be three positive values not above Nyquist.');
        state = initialize_axis_butterworth_rate_filter( ...
            cutoff,sample_time_s,initial_value,allow_above_nyquist);
    case "notch"
        assert(isfinite(frequency_Hz) && frequency_Hz>0 && ...
            frequency_Hz<0.5/sample_time_s, ...
            'Notch center must lie below Nyquist.');
        assert(isfinite(Q) && Q>0,'Notch Q must be positive.');
        K = 2/sample_time_s;
        % Prewarp so the digital zero is exactly at frequency_Hz rather
        % than at the unwarped bilinear image of 2*pi*frequency_Hz.
        w0 = K*tan(pi*frequency_Hz*sample_time_s);
        % Bilinear-transform coefficients, normalized by the denominator
        % leading coefficient.  DC and Nyquist gains are both unity.
        a0 = K^2 + (w0/Q)*K + w0^2;
        state.b0 = (K^2+w0^2)/a0;
        state.b1 = 2*(w0^2-K^2)/a0;
        state.b2 = (K^2+w0^2)/a0;
        state.a1 = 2*(w0^2-K^2)/a0;
        state.a2 = (K^2-(w0/Q)*K+w0^2)/a0;
        state.sample_time_s = sample_time_s;
        state.center_frequency_Hz = frequency_Hz;
        state.Q = Q;
        state.x1 = initial_value(:);
        state.x2 = initial_value(:);
        state.y1 = initial_value(:);
        state.y2 = initial_value(:);
        state.initialized = true;
        state.enabled = true;
        state.mode = 'notch';
    otherwise
        error('initialize_rate_feedback_filter:mode', ...
            'Unknown rate-feedback filter mode: %s',mode);
end

function state = initialize_axis_butterworth_rate_filter(cutoff,h,initial_value,allow_above_nyquist)
axis_state = repmat(struct('b0',0,'b1',0,'b2',0,'a1',0,'a2',0, ...
    'x1',0,'x2',0,'y1',0,'y2',0),3,1);
for i=1:3
    q=initialize_butterworth_rate_filter(cutoff(i),h,initial_value(i), ...
        allow_above_nyquist);
    axis_state(i).b0=q.b0; axis_state(i).b1=q.b1; axis_state(i).b2=q.b2;
    axis_state(i).a1=q.a1; axis_state(i).a2=q.a2; axis_state(i).x1=q.x1;
    axis_state(i).x2=q.x2; axis_state(i).y1=q.y1; axis_state(i).y2=q.y2;
end
state=struct('enabled',true,'mode','butterworth_axis', ...
    'cutoff_frequency_Hz',cutoff(:),'sample_time_s',h,'axis_state',axis_state);
end
end
