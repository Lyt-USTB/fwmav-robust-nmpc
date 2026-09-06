function B = bernstein_basis(s, degree, derivative_order)
%BERNSTEIN_BASIS Bernstein basis and normalized-coordinate derivatives.

s = reshape(s,1,[]);
if derivative_order > degree
    B = zeros(degree+1,numel(s));
    return
end

reduced_degree = degree-derivative_order;
base = zeros(reduced_degree+1,numel(s));
for k = 0:reduced_degree
    base(k+1,:) = nchoosek(reduced_degree,k) .* s.^k ...
        .* (1-s).^(reduced_degree-k);
end

if derivative_order == 0
    B = base;
    return
end

difference_operator = diff(eye(degree+1),derivative_order,1);
scale = factorial(degree)/factorial(reduced_degree);
B = scale*difference_operator'*base;
end
