function [wrench,jacobian] = gamma6_lookup(lut_or_path,u,source)
%GAMMA6_LOOKUP Gamma6 interpolation and analytic interpolation gradient.

if nargin<3 || isempty(source), source = "unknown"; end

if ischar(lut_or_path) || isstring(lut_or_path)
    data = load(lut_or_path,'lut');
    lut = data.lut;
else
    lut = lut_or_path;
end
u = u(:);
assert(numel(u)==4,'Gamma6 input must be [f_L,f_R,delta_p,delta_y].');
if isfield(lut,'schema_version') && lut.schema_version>=2
    [u_eval,~,outside] = gamma6_prepare_query(lut,u,source);
    if any(outside)
        error('Gamma6 input lies outside the LUT domain.');
    end
    if isfield(lut,'spline_cache')
        [wrench,jacobian] = wing_pair_spline_lookup_cached(lut,u_eval);
    else
        [wrench,jacobian] = wing_pair_spline_lookup(lut,u_eval);
    end
    return
end
grids = {lut.grid.f_L_Hz,lut.grid.f_R_Hz, ...
    lut.grid.delta_p_rad,lut.grid.delta_y_rad};
 [u_eval,~,outside] = gamma6_prepare_query(lut,u,source);
for dimension = 1:4
    assert(~outside, ...
        'Gamma6 input %d lies outside the LUT domain.',dimension);
end

wrench = zeros(6,1);
for component = 1:6
    values = lut.wrench(:,:,:,:,component);
    wrench(component) = interpn(grids{1},grids{2},grids{3},grids{4}, ...
        values,u_eval(1),u_eval(2),u_eval(3),u_eval(4),'linear');
end

[lower,alpha,width] = interpolation_cell(grids,u_eval);
jacobian = zeros(6,4);
for corner = 0:15
    bits = bitget(corner,1:4);
    subs = lower+bits;
    corner_wrench = reshape(lut.wrench( ...
        subs(1),subs(2),subs(3),subs(4),:),6,1);
    for derivative_dimension = 1:4
        derivative_weight = 1;
        for dimension = 1:4
            if dimension == derivative_dimension
                derivative_weight = derivative_weight ...
                    * (2*bits(dimension)-1)/width(dimension);
            elseif bits(dimension)
                derivative_weight = derivative_weight*alpha(dimension);
            else
                derivative_weight = derivative_weight*(1-alpha(dimension));
            end
        end
        jacobian(:,derivative_dimension) = ...
            jacobian(:,derivative_dimension)+derivative_weight*corner_wrench;
    end
end
end

function [wrench,jacobian] = wing_pair_spline_lookup(lut,u)
grids = {lut.grid.f_Hz,lut.grid.delta_p_rad,lut.grid.delta_y_rad};
left_query = [u(1);u(3);u(4)];
right_source_query = [u(2);u(3);-u(4)];
parity = lut.right_from_left.wrench_parity(:);
left = zeros(6,1);
right_source = zeros(6,1);
left_gradient = zeros(6,3);
right_source_gradient = zeros(6,3);
for component = 1:6
    values = lut.left_wrench(:,:,:,component);
    [left(component),left_gradient(component,:)] = ...
        tensor_spline3_value_gradient(grids,values,left_query);
    [right_source(component),right_source_gradient(component,:)] = ...
        tensor_spline3_value_gradient(grids,values,right_source_query);
end
wrench = left+parity.*right_source;
jacobian = zeros(6,4);
jacobian(:,1) = left_gradient(:,1);
jacobian(:,2) = parity.*right_source_gradient(:,1);
jacobian(:,3) = left_gradient(:,2)+parity.*right_source_gradient(:,2);
jacobian(:,4) = left_gradient(:,3)-parity.*right_source_gradient(:,3);
end

function [wrench,jacobian] = wing_pair_spline_lookup_cached(lut,u)
% Evaluate the same wing-pair spline using coefficients prepared once.
left_query = [u(1);u(3);u(4)];
right_source_query = [u(2);u(3);-u(4)];
parity = lut.right_from_left.wrench_parity(:);
left = zeros(6,1);
right_source = zeros(6,1);
left_gradient = zeros(6,3);
right_source_gradient = zeros(6,3);
for component=1:6
    cache = lut.spline_cache.components{component};
    [left(component),left_gradient(component,:)] = ...
        tensor_spline3_cached_value_gradient(cache,left_query);
    [right_source(component),right_source_gradient(component,:)] = ...
        tensor_spline3_cached_value_gradient(cache,right_source_query);
end
wrench = left+parity.*right_source;
jacobian = zeros(6,4);
jacobian(:,1) = left_gradient(:,1);
jacobian(:,2) = parity.*right_source_gradient(:,1);
jacobian(:,3) = left_gradient(:,2)+parity.*right_source_gradient(:,2);
jacobian(:,4) = left_gradient(:,3)-parity.*right_source_gradient(:,3);
end

function [lower,alpha,width] = interpolation_cell(grids,u)
lower = zeros(1,4);
alpha = zeros(1,4);
width = zeros(1,4);
for dimension = 1:4
    grid = grids{dimension};
    if u(dimension) == grid(end)
        lower(dimension) = numel(grid)-1;
    else
        lower(dimension) = find(grid<=u(dimension),1,'last');
    end
    width(dimension) = grid(lower(dimension)+1)-grid(lower(dimension));
    alpha(dimension) = ...
        (u(dimension)-grid(lower(dimension)))/width(dimension);
end
end
