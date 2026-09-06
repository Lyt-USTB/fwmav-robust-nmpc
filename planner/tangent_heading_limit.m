function [psi,psidot,tangent_xy,derivative_order] = ...
    tangent_heading_limit(C,T,s,approach_sign,speed_tolerance)
%TANGENT_HEADING_LIMIT One-sided path-tangent heading at zero-speed ends.

if nargin < 5
    speed_tolerance = 1e-9;
end
degree = size(C,2)-1;
for order = 1:degree
    derivative = evaluate_polynomial_segment(C,T,s,order);
    horizontal = derivative(1:2);
    if norm(horizontal) > speed_tolerance
        derivative_order = order;
        direction = approach_sign^(order-1)*horizontal;
        tangent_xy = direction/norm(direction);
        psi = atan2(-tangent_xy(1),tangent_xy(2));
        if order < degree
            next_derivative = evaluate_polynomial_segment(C,T,s,order+1);
            psidot = (horizontal(1)*next_derivative(2) ...
                - horizontal(2)*next_derivative(1)) ...
                /(order*sum(horizontal.^2));
        else
            psidot = 0;
        end
        return
    end
end
error('No one-sided horizontal tangent can be determined.');
end
