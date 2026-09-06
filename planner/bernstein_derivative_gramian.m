function H = bernstein_derivative_gramian(degree, derivative_order)
%BERNSTEIN_DERIVATIVE_GRAMIAN Integral of derivative-basis outer products.

reduced_degree = degree-derivative_order;
G = zeros(reduced_degree+1);
for i = 0:reduced_degree
    for j = 0:reduced_degree
        G(i+1,j+1) = nchoosek(reduced_degree,i) ...
            * nchoosek(reduced_degree,j) ...
            / ((2*reduced_degree+1)*nchoosek(2*reduced_degree,i+j));
    end
end
difference_operator = diff(eye(degree+1),derivative_order,1);
scale = factorial(degree)/factorial(reduced_degree);
H = scale^2*difference_operator'*G*difference_operator;
H = 0.5*(H+H');
end
