function [U_eval,ulp_clamped,outside] = gamma6_prepare_query(lut,U,source)
%GAMMA6_PREPARE_QUERY Apply the endpoint round-off policy.
% A query that misses an LUT endpoint by at most
% 8*eps*max(1,abs(grid_endpoint)) is counted separately and evaluated at
% the endpoint.  A query farther outside stays out of domain, is recorded
% by the monitor, and reaches the caller's normal error path.
if nargin<3 || isempty(source), source = "unknown"; end
U = double(U);
if isvector(U), U = reshape(U,4,[]); end
assert(size(U,1)==4,'Gamma6 input must be 4-by-N.');
[lower_bound,upper_bound] = local_bounds(lut);
tol_lower = 8*eps*max(1,abs(lower_bound));
tol_upper = 8*eps*max(1,abs(upper_bound));
outside = any(U < lower_bound-tol_lower | U > upper_bound+tol_upper,1);
near_lower = U < lower_bound & ~outside;
near_upper = U > upper_bound & ~outside;
ulp_clamped = any(near_lower | near_upper,1);
U_eval = U;
for d=1:4
    idx = near_lower(d,:);
    U_eval(d,idx) = lower_bound(d);
    idx = near_upper(d,:);
    U_eval(d,idx) = upper_bound(d);
end
% Record every query.  A near-endpoint value is passed in its clamped form
% so it does not pollute the true out-of-domain counter, while a genuine
% out-of-domain value is passed through and so still logs before throwing.
gamma6_domain_monitor('record',lut,U_eval,source);
if any(ulp_clamped)
    gamma6_domain_monitor('record_ulp_clamp',lut,U(:,ulp_clamped),source);
end
end

function [lower_bound,upper_bound] = local_bounds(lut)
if isfield(lut,'schema_version') && lut.schema_version>=2
    lower_bound = [lut.grid.f_Hz(1);lut.grid.f_Hz(1); ...
        lut.grid.delta_p_rad(1);lut.grid.delta_y_rad(1)];
    upper_bound = [lut.grid.f_Hz(end);lut.grid.f_Hz(end); ...
        lut.grid.delta_p_rad(end);lut.grid.delta_y_rad(end)];
else
    lower_bound = [lut.grid.f_L_Hz(1);lut.grid.f_R_Hz(1); ...
        lut.grid.delta_p_rad(1);lut.grid.delta_y_rad(1)];
    upper_bound = [lut.grid.f_L_Hz(end);lut.grid.f_R_Hz(end); ...
        lut.grid.delta_p_rad(end);lut.grid.delta_y_rad(end)];
end
end
