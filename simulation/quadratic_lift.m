function F_quad = quadratic_lift(v_B,cfg)
%QUADRATIC_LIFT Even-in-speed cycle-average lift increment.
% The coefficients are full-precision no-intercept v^2 fits.  The optional
% configuration switch defaults to enabled when the field is absent.

v_B = v_B(:);
assert(numel(v_B)==3,'v_B must be a three-vector.');
enabled = true;
g = [0.0035578780077290153; ...
     0.0095922981754420350; ...
     0.0057755782265702296];
if isfield(cfg,'predictor') && isfield(cfg.predictor,'quadratic_lift')
    s = cfg.predictor.quadratic_lift;
    if isfield(s,'enabled'), enabled = logical(s.enabled); end
    if isfield(s,'g'), g = double(s.g(:)); end
end
assert(numel(g)==3 && all(isfinite(g)), ...
    'Lift-quadratic coefficients must be finite 3-vectors.');
if ~enabled
    F_quad = zeros(3,1);
else
    F_quad = [0;0;sum(g.*(v_B.^2))];
end
end
