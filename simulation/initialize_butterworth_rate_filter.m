function state = initialize_butterworth_rate_filter(cutoff_frequency_Hz,sample_time_s,initial_value,allow_above_nyquist)
%INITIALIZE_BUTTERWORTH_RATE_FILTER Fixed second-order low-pass state.
% The transfer function is the analog Butterworth prototype
% wc^2/(s^2 + sqrt(2)*wc*s + wc^2), discretized by the bilinear transform.
arguments
    cutoff_frequency_Hz (1,1) double {mustBePositive}
    sample_time_s (1,1) double {mustBePositive}
    initial_value (3,1) double = zeros(3,1)
    allow_above_nyquist (1,1) logical = false
end
% The 10 and 20 Hz cutoffs are discretized at the 20-Hz
% controller sample, including equality at Nyquist.  The bilinear formula
% below remains finite at that boundary; values above it remain rejected.
assert(allow_above_nyquist || cutoff_frequency_Hz <= 0.5/sample_time_s, ...
    'Butterworth cutoff must not exceed the Nyquist frequency.');
wc = 2*pi*cutoff_frequency_Hz;
K = 2/sample_time_s;
a0 = K^2 + sqrt(2)*wc*K + wc^2;
state.b0 = wc^2/a0;
state.b1 = 2*wc^2/a0;
state.b2 = wc^2/a0;
state.a1 = (-2*K^2 + 2*wc^2)/a0;
state.a2 = (K^2 - sqrt(2)*wc*K + wc^2)/a0;
state.sample_time_s = sample_time_s;
state.cutoff_frequency_Hz = cutoff_frequency_Hz;
state.x1 = initial_value(:);
state.x2 = initial_value(:);
state.y1 = initial_value(:);
state.y2 = initial_value(:);
state.initialized = true;
end
