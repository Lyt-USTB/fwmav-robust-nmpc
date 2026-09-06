function values = evaluate_polynomial_segment(coefficients,duration,s,derivative_order)
%EVALUATE_POLYNOMIAL_SEGMENT Evaluate a physical-time derivative.

degree = size(coefficients,2)-1;
values = coefficients*bernstein_basis(s,degree,derivative_order) ...
    / duration^derivative_order;
end
