function [value,gradient] = tensor_spline3_value_gradient(grids,values,query)
%TENSOR_SPLINE3_VALUE_GRADIENT Tensor not-a-knot cubic spline and derivative.
% The value is the same tensor-product spline used by
% interpn(...,'spline').  Derivatives are evaluated analytically from the
% one-dimensional piecewise-polynomial coefficients; no finite difference
% or linear-interpolation fallback is used.

assert(iscell(grids) && numel(grids)==3, ...
    'Three spline grids are required.');
query = query(:);
assert(numel(query)==3,'The spline query must contain three coordinates.');
grid_size = cellfun(@numel,grids);
assert(isequal(size(values),grid_size), ...
    'Spline value array dimensions must match the three grids.');
for dimension = 1:3
    grids{dimension} = grids{dimension}(:)';
    assert(all(diff(grids{dimension})>0), ...
        'Spline grids must be strictly increasing.');
    assert(query(dimension)>=grids{dimension}(1) ...
        && query(dimension)<=grids{dimension}(end), ...
        'Spline query dimension %d is outside the LUT domain.',dimension);
end

% First contract the frequency dimension, retaining its derivative.
n2 = grid_size(2);
n3 = grid_size(3);
value_after_1 = zeros(n2,n3);
derivative_1_after_1 = zeros(n2,n3);
for index_2 = 1:n2
    for index_3 = 1:n3
        pp = spline(grids{1},reshape(values(:,index_2,index_3),1,[]));
        [value_after_1(index_2,index_3), ...
            derivative_1_after_1(index_2,index_3)] = ...
            pp_value_derivative(pp,query(1));
    end
end

% Contract delta_p.  Interpolate the already analytic frequency
% derivative through the remaining tensor dimensions.
value_after_2 = zeros(n3,1);
derivative_1_after_2 = zeros(n3,1);
derivative_2_after_2 = zeros(n3,1);
for index_3 = 1:n3
    pp_value = spline(grids{2},value_after_1(:,index_3)');
    [value_after_2(index_3),derivative_2_after_2(index_3)] = ...
        pp_value_derivative(pp_value,query(2));
    pp_derivative_1 = spline(grids{2}, ...
        derivative_1_after_1(:,index_3)');
    derivative_1_after_2(index_3) = ...
        ppval(pp_derivative_1,query(2));
end

% Final contraction in delta_y.
pp_value = spline(grids{3},value_after_2');
[value,derivative_3] = pp_value_derivative(pp_value,query(3));
derivative_1 = ppval(spline(grids{3},derivative_1_after_2'),query(3));
derivative_2 = ppval(spline(grids{3},derivative_2_after_2'),query(3));
gradient = [derivative_1,derivative_2,derivative_3];
end

function [value,derivative] = pp_value_derivative(pp,query)
% Evaluate a scalar pp spline and its exact first derivative.
[breaks,coefficients,piece_count,order,dimension] = unmkpp(pp);
assert(dimension==1,'Only scalar piecewise polynomials are supported.');
piece = find(breaks<=query,1,'last');
piece = min(max(piece,1),piece_count);
offset = query-breaks(piece);
coefficient_row = coefficients(piece,:);
value = polyval(coefficient_row,offset);
derivative_coefficients = coefficient_row(1:order-1) ...
    .*(order-1:-1:1);
derivative = polyval(derivative_coefficients,offset);
end
