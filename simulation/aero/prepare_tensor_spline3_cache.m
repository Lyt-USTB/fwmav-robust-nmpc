function cache = prepare_tensor_spline3_cache(grids,data)
%PREPARE_TENSOR_SPLINE3_CACHE Cache an exact tensor-product cubic spline.
% Coefficients are generated with MATLAB's not-a-knot SPLINE once. The
% resulting cell polynomials are algebraically identical to sequential
% spline/ppval contractions.
assert(iscell(grids) && numel(grids)==3, ...
    'Three spline grids are required.');
grids = cellfun(@(g) double(g(:).'),grids,'UniformOutput',false);
data = double(data);
[n1,n2,n3] = size(data);
assert(all([n1,n2,n3]>=2),'Each spline dimension needs at least two points.');
sizes = [n1,n2,n3];
for d=1:3
    assert(numel(grids{d})==sizes(d) && all(diff(grids{d})>0), ...
        'Spline grid dimensions are invalid.');
end

% MATLAB pp coefficients are descending powers [3 2 1 0].
c1 = zeros(n1-1,4,n2,n3);
for i2=1:n2
    for i3=1:n3
        pp = spline(grids{1},reshape(data(:,i2,i3),1,[]));
        [breaks,coefs] = unmkpp(pp);
        assert(numel(breaks)==n1 && isequal(size(coefs),[n1-1,4]), ...
            'Unexpected first-axis spline representation.');
        c1(:,:,i2,i3) = coefs;
    end
end

% Spline interpolation is linear, so contract the second axis coefficient-
% wise instead of rebuilding a spline for every query.
c2 = zeros(n1-1,4,n2-1,4,n3);
for i1=1:n1-1
    for a=1:4
        for i3=1:n3
            line = reshape(c1(i1,a,:,i3),1,[]);
            pp = spline(grids{2},line);
            [~,coefs] = unmkpp(pp);
            c2(i1,a,:,:,i3) = reshape(coefs,1,1,n2-1,4,1);
        end
    end
end

% Contract the third axis to obtain one 4-by-4-by-4 polynomial per cell.
coefficients = zeros(n1-1,n2-1,n3-1,4,4,4);
for i1=1:n1-1
    for i2=1:n2-1
        for a=1:4
            for b=1:4
                line = reshape(c2(i1,a,i2,b,:),1,[]);
                pp = spline(grids{3},line);
                [~,coefs] = unmkpp(pp);
                coefficients(i1,i2,:,a,b,:) = ...
                    reshape(coefs,1,1,n3-1,1,1,4);
            end
        end
    end
end
cache = struct('grids',{grids},'coefficients',coefficients, ...
    'schema_version',1);
end
