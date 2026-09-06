function [C,A,T] = unpack_planner_decision(z,cfg)
%UNPACK_PLANNER_DECISION Recover position, heading, and duration variables.

n_position = 3*cfg.n_position_coeff*cfg.n_segments;
C = reshape(z(1:n_position),3,cfg.n_position_coeff,cfg.n_segments);
cursor = n_position;
if cfg.include_heading_decision
    n_heading = cfg.n_heading_coeff*cfg.n_segments;
    A = reshape(z(cursor+(1:n_heading)), ...
        cfg.n_heading_coeff,cfg.n_segments);
    cursor = cursor+n_heading;
else
    A = zeros(0,cfg.n_segments);
end
T = z(cursor+(1:cfg.n_segments));
T = T(:);
end
