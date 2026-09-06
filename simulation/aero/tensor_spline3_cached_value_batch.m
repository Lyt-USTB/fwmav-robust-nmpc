function values = tensor_spline3_cached_value_batch(cache,Q)
%TENSOR_SPLINE3_CACHED_VALUE_BATCH Evaluate cached tensor spline values.
Q = double(Q);
if isvector(Q), Q=reshape(Q,3,[]); end
assert(size(Q,1)==3,'Cached spline queries must be 3-by-N.');
values = zeros(1,size(Q,2));
for k=1:size(Q,2)
    [values(k),~] = tensor_spline3_cached_value_gradient(cache,Q(:,k));
end
end
