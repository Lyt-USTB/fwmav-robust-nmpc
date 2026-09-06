function [at_boundary,command_clipped] = input_saturation_status( ...
    u_raw,u_applied,lower,upper)
%INPUT_SATURATION_STATUS Distinguish an active bound from post hoc clipping.

u_raw = u_raw(:);
u_applied = u_applied(:);
lower = lower(:);
upper = upper(:);
assert(isequal(size(u_raw),size(u_applied),size(lower),size(upper)), ...
    'Input and bound vectors must have identical sizes.');
tolerance = max(1e-9,1e-7*(upper-lower));
at_boundary = any(u_applied<=lower+tolerance ...
    | u_applied>=upper-tolerance);
command_clipped = any(abs(u_raw-u_applied)>tolerance);
end
