function result = settle_hover_periodic_state(cfg,inner,wingbeats,eta_reference,rate_filter_config,initial_state)
%SETTLE_HOVER_PERIODIC_STATE Lock p/v while onboard cascade reaches cycle.

arguments
    cfg struct
    inner struct
    wingbeats (1,1) double {mustBeInteger,mustBePositive} = 32
    eta_reference (3,1) double = zeros(3,1)
    rate_filter_config struct = struct('enabled',false)
    initial_state (14,1) double = zeros(14,1)
end
f_hover = mean(cfg.input.trim(1:2));
duration_s = wingbeats/f_hover;
h = cfg.plant.integration_step;
steps = round(duration_s/h);
if nargin < 6 || isempty(initial_state)
    x = zeros(14,1);
    x(3) = 1;
else
    x = double(initial_state(:));
    assert(numel(x)==14 && all(isfinite(x)), ...
        'initial_state must be a finite 14-vector.');
end
u_outer = cfg.input.trim;
time = 0;
maximum_rate = zeros(3,1);
saturated_steps = 0;
last_u = u_outer;
state_history = nan(14,steps+1);
input_history = nan(4,steps);
saturation_history = false(1,steps);
state_history(:,1) = x;
rate_filter_mode = "none";
if isfield(rate_filter_config,'mode') && ...
        strlength(string(rate_filter_config.mode))>0
    rate_filter_mode = lower(string(rate_filter_config.mode));
elseif isfield(rate_filter_config,'enabled') && ...
        logical(rate_filter_config.enabled)
    % A cutoff given without an explicit mode selects the fixed Butterworth
    % filter.
    rate_filter_mode = "butterworth";
end
rate_filter_enabled = rate_filter_mode~="none";
if rate_filter_enabled
    if rate_filter_mode=="notch"
        rate_filter_state = initialize_rate_feedback_filter( ...
            rate_filter_mode,h,x(10:12), ...
            rate_filter_config.center_frequency_Hz,rate_filter_config.Q);
    else
        rate_filter_state = initialize_rate_feedback_filter( ...
            rate_filter_mode,h,x(10:12), ...
            rate_filter_config.cutoff_frequency_Hz,NaN);
    end
else
    rate_filter_state = struct('enabled',false,'mode','none');
end
for step = 1:steps
    omega_rate_feedback = x(10:12);
    if rate_filter_enabled
        [omega_rate_feedback,rate_filter_state] = ...
            rate_feedback_filter_step(omega_rate_feedback,rate_filter_state);
    end
    inner_output = attitude_inner_command( ...
        u_outer,x(7:9),omega_rate_feedback,eta_reference,inner);
    last_u = inner_output.u_applied;
    saturated_steps = saturated_steps+inner_output.saturated;
    x = attitude_phase_rk4(time,x,last_u,cfg);
    time = time+h;
    maximum_rate = max(maximum_rate,abs(x(10:12)));
    state_history(:,step+1) = x;
    input_history(:,step) = last_u;
    saturation_history(step) = inner_output.saturated;
end
period_steps = max(2,round((1/f_hover)/h));
state_start = max(1,size(state_history,2)-period_steps+1);
last_period_state = state_history(:,state_start:end);
input_start = max(1,size(input_history,2)-period_steps+1);
last_period_input = input_history(:,input_start:end);
last_period_saturation = saturation_history(input_start:end);
attitude_unwrapped = unwrap(last_period_state(7:9,:),[],2);
result.state = x;
result.duration_s = time;
result.steps = steps;
result.requested_wingbeats = wingbeats;
result.completed_hover_periods = time*f_hover;
result.maximum_abs_rate_radps = maximum_rate;
result.saturation_fraction = saturated_steps/steps;
result.last_applied_input = last_u;
result.period_steps = period_steps;
result.last_period_state = last_period_state;
result.last_period_input = last_period_input;
result.last_period_attitude_mean_rad = mean(attitude_unwrapped,2);
result.last_period_rate_mean_radps = mean(last_period_state(10:12,:),2);
result.last_period_attitude_peak_to_peak_rad = ...
    max(attitude_unwrapped,[],2)-min(attitude_unwrapped,[],2);
result.last_period_rate_peak_to_peak_radps = ...
    max(last_period_state(10:12,:),[],2)-min(last_period_state(10:12,:),[],2);
result.last_period_saturation_fraction = mean(last_period_saturation);
result.eta_reference_rad = eta_reference(:);
result.K_att = inner.K_att;
result.rate_feedback_filter_enabled = rate_filter_enabled;
result.rate_feedback_filter_mode = char(rate_filter_mode);
if rate_filter_enabled
    if rate_filter_mode=="notch"
        result.rate_feedback_filter_cutoff_Hz = NaN;
        result.rate_feedback_filter_center_Hz = ...
            rate_filter_config.center_frequency_Hz;
        result.rate_feedback_filter_Q = rate_filter_config.Q;
    else
        result.rate_feedback_filter_cutoff_Hz = ...
            rate_filter_config.cutoff_frequency_Hz;
        result.rate_feedback_filter_center_Hz = NaN;
        result.rate_feedback_filter_Q = NaN;
    end
    result.rate_feedback_filter_state = rate_filter_state;
else
    result.rate_feedback_filter_cutoff_Hz = NaN;
    result.rate_feedback_filter_center_Hz = NaN;
    result.rate_feedback_filter_Q = NaN;
    result.rate_feedback_filter_state = struct('enabled',false);
end
end

function x_next = attitude_phase_rk4(t,x,u,cfg)
h = cfg.plant.integration_step;
k1 = locked_rhs(t,x,u,cfg);
k2 = locked_rhs(t+h/2,x+h*k1/2,u,cfg);
k3 = locked_rhs(t+h/2,x+h*k2/2,u,cfg);
k4 = locked_rhs(t+h,x+h*k3,u,cfg);
x_next = x+h*(k1+2*k2+2*k3+k4)/6;
x_next(1:6) = x(1:6);
x_next(13:14) = mod(x_next(13:14),2*pi);
end

function xdot = locked_rhs(t,x,u,cfg)
xdot = plant_rhs(t,x,u,cfg,struct);
xdot(1:6) = 0;
end
