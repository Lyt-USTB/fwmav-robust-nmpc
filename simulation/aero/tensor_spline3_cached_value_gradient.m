function [value,gradient] = tensor_spline3_cached_value_gradient(cache,query)
%TENSOR_SPLINE3_CACHED_VALUE_GRADIENT Evaluate a cached tensor spline.
query = double(query(:));
assert(numel(query)==3,'The spline query must contain three coordinates.');
grids = cache.grids;
cell_index = zeros(1,3);
delta = zeros(1,3);
for d=1:3
    grid = grids{d};
    assert(query(d)>=grid(1) && query(d)<=grid(end), ...
        'Spline query dimension %d is outside the LUT domain.',d);
    if query(d)==grid(end)
        cell_index(d)=numel(grid)-1;
    else
        cell_index(d)=find(grid<=query(d),1,'last');
    end
    delta(d)=query(d)-grid(cell_index(d));
end
powers = 3:-1:0;
p1 = delta(1).^powers;
p2 = delta(2).^powers;
p3 = delta(3).^powers;
dp1 = [3*delta(1)^2,2*delta(1),1,0];
dp2 = [3*delta(2)^2,2*delta(2),1,0];
dp3 = [3*delta(3)^2,2*delta(3),1,0];
C = squeeze(cache.coefficients(cell_index(1),cell_index(2), ...
    cell_index(3),:,:,:));
value = 0;
gradient = zeros(1,3);
for a=1:4
    for b=1:4
        for c=1:4
            coefficient = C(a,b,c);
            value = value + coefficient*p1(a)*p2(b)*p3(c);
            gradient(1) = gradient(1) + coefficient*dp1(a)*p2(b)*p3(c);
            gradient(2) = gradient(2) + coefficient*p1(a)*dp2(b)*p3(c);
            gradient(3) = gradient(3) + coefficient*p1(a)*p2(b)*dp3(c);
        end
    end
end
end
