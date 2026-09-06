function [output,state] = rate_feedback_filter_step(input,state)
%RATE_FEEDBACK_FILTER_STEP Apply one fixed-coefficient rate-feedback biquad.

arguments
    input (3,1) double
    state struct
end

assert(isfield(state,'enabled') && state.enabled, ...
    'Rate-feedback filter state is not enabled.');
mode = lower(string(state.mode));
switch mode
    case {"butterworth","notch"}
        [output,state] = biquad_rate_filter_step(input,state);
    case "butterworth_axis"
        output=zeros(3,1);
        for i=1:3
            axis_state = state.axis_state(i);
            [scalar_output,axis_state] = scalar_biquad_rate_filter_step(input(i),axis_state);
            output(i) = scalar_output;
            state.axis_state(i) = axis_state;
        end
    otherwise
        error('rate_feedback_filter_step:mode', ...
            'Unsupported enabled filter mode: %s',mode);
end

function [output,state] = scalar_biquad_rate_filter_step(input,state)
input = double(input(1));
x1 = double(state.x1(1)); x2 = double(state.x2(1));
y1 = double(state.y1(1)); y2 = double(state.y2(1));
output=state.b0*input+state.b1*x1+state.b2*x2- ...
    state.a1*y1-state.a2*y2;
state.x2=x1; state.x1=input; state.y2=y1; state.y1=output;
end
end

function [output,state] = biquad_rate_filter_step(input,state)
x = input(:);
output = state.b0*x + state.b1*state.x1 + state.b2*state.x2 ...
    - state.a1*state.y1 - state.a2*state.y2;
state.x2 = state.x1;
state.x1 = x;
state.y2 = state.y1;
state.y1 = output;
end
