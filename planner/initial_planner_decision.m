function z0 = initial_planner_decision(cfg)
%INITIAL_PLANNER_DECISION Static-hover-compatible position seed.

waypoints = [cfg.start.position,cfg.interface_waypoints,cfg.finish.position];
C = zeros(3,cfg.n_position_coeff,cfg.n_segments);

% h has zero endpoint derivatives through jerk. The bump has sixth-order
% endpoint zeros, preserving both those conditions and tangent-heading limits.
h_monomial = [0,0,0,0,35,-84,70,-20, ...
    zeros(1,cfg.position_degree-7)];
h = monomial_to_bernstein(h_monomial);
if cfg.position_degree >= 12
    bump_monomial = [zeros(1,6),4096,-24576,61440,-81920, ...
        61440,-24576,4096,zeros(1,cfg.position_degree-12)];
    bump = monomial_to_bernstein(bump_monomial);
else
    bump = zeros(1,cfg.n_position_coeff);
end

for segment = 1:cfg.n_segments
    p0 = waypoints(:,segment);
    p1 = waypoints(:,segment+1);
    C(:,:,segment) = repmat(p0,1,cfg.n_position_coeff) ...
        + (p1-p0).*h + cfg.initial_bump(:,segment).*bump;
end

if cfg.include_heading_decision
    A = initial_heading_coefficients(cfg);
    z0 = [C(:);A(:);cfg.duration_initial(:)];
else
    z0 = [C(:);cfg.duration_initial(:)];
end
end

function A = initial_heading_coefficients(cfg)
% Placeholder used only after the four-dimensional formulation is enabled.
if ~isfield(cfg,'heading_seed_waypoints')
    error('Heading seed waypoints are required for a heading-decision seed.');
end
A = zeros(cfg.n_heading_coeff,cfg.n_segments);
for segment = 1:cfg.n_segments
    a0 = cfg.heading_seed_waypoints(segment);
    a1 = cfg.heading_seed_waypoints(segment+1);
    h = smoothstep_bernstein(cfg.heading_degree);
    A(:,segment) = a0+(a1-a0)*h(:);
end
end

function h = smoothstep_bernstein(degree)
if degree ~= 7
    error('The specified heading seed is defined for degree seven.');
end
h = monomial_to_bernstein([0,0,0,0,35,-84,70,-20]);
end

function bernstein = monomial_to_bernstein(monomial)
degree = numel(monomial)-1;
bernstein = zeros(size(monomial));
for k = 0:degree
    for i = 0:k
        bernstein(k+1) = bernstein(k+1) + monomial(i+1) ...
            * nchoosek(k,i)/nchoosek(degree,i);
    end
end
end
