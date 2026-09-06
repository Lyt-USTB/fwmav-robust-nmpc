function wrench = gamma6_lookup_batch(lut_or_path,U,source)
%GAMMA6_LOOKUP_BATCH Exact Gamma6 spline values for many actuator inputs.
% U is 4-by-N with columns [f_L; f_R; delta_p; delta_y].  For the current
% three-dimensional wing-pair LUT this reuses the frequency-direction spline
% coefficients and evaluates all samples without changing the spline
% definition.  It is a performance implementation of Gamma6, not an
% interpolation or mean-input approximation.
if ischar(lut_or_path) || isstring(lut_or_path)
    data = load(lut_or_path,'lut');
    lut = data.lut;
else
    lut = lut_or_path;
end
U = double(U);
if isvector(U), U=reshape(U,4,[]); end
assert(size(U,1)==4,'Batch Gamma6 input must be 4-by-N.');
if nargin<3 || isempty(source), source = "unknown"; end
if isfield(lut,'schema_version') && lut.schema_version>=2
    [U_eval,~,outside] = gamma6_prepare_query(lut,U,source);
    if any(outside)
        error('Batch Gamma6 query lies outside the LUT domain.');
    end
    grids={lut.grid.f_Hz(:)',lut.grid.delta_p_rad(:)',lut.grid.delta_y_rad(:)'};
    for d=1:3
        if d==1
            q=U_eval(1,:);
        elseif d==2
            q=U_eval(3,:);
        else
            q=-U_eval(4,:);
        end
        assert(all(q>=grids{d}(1) & q<=grids{d}(end)), ...
            'Batch Gamma6 query lies outside the LUT domain.');
    end
    left_q=[U_eval(1,:);U_eval(3,:);U_eval(4,:)];
    right_q=[U_eval(2,:);U_eval(3,:);-U_eval(4,:)];
    left=zeros(6,size(U,2)); right_source=zeros(size(left));
    for component=1:6
        if isfield(lut,'spline_cache')
            cache = lut.spline_cache.components{component};
            left(component,:)=tensor_spline3_cached_value_batch(cache,left_q);
            right_source(component,:)=tensor_spline3_cached_value_batch(cache,right_q);
        else
            left(component,:)=tensor_spline3_value_batch(grids, ...
                lut.left_wrench(:,:,:,component),left_q);
            right_source(component,:)=tensor_spline3_value_batch(grids, ...
                lut.left_wrench(:,:,:,component),right_q);
        end
    end
    wrench=left+lut.right_from_left.wrench_parity(:).*right_source;
else
    % Compatibility path for four-dimensional lookup tables.  The current
    % schema does not take it.
    wrench=zeros(6,size(U,2));
    for k=1:size(U,2)
        wrench(:,k)=gamma6_lookup(lut,U(:,k));
    end
end
end

function values=tensor_spline3_value_batch(grids,data,Q)
% Tensor-product not-a-knot cubic spline values, vectorized over queries.
nq=size(Q,2); n2=numel(grids{2}); n3=numel(grids{3});
value_after_1=zeros(n2,n3,nq);
for i2=1:n2
    for i3=1:n3
        pp=spline(grids{1},reshape(data(:,i2,i3),1,[]));
        value_after_1(i2,i3,:)=reshape(ppval(pp,Q(1,:)),1,1,nq);
    end
end
values=zeros(1,nq);
for k=1:nq
    value_after_2=zeros(n3,1);
    for i3=1:n3
        pp=spline(grids{2},reshape(value_after_1(:,i3,k),1,[]));
        value_after_2(i3)=ppval(pp,Q(2,k));
    end
    pp=spline(grids{3},reshape(value_after_2,1,[]));
    values(k)=ppval(pp,Q(3,k));
end
end
