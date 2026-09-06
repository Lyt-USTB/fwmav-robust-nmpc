function lut = prepare_gamma6_spline_cache(lut)
%PREPARE_GAMMA6_SPLINE_CACHE Build the v2 wing-pair spline cache once.
% The cache is an implementation artifact.  It contains only not-a-knot
% coefficients generated from the existing LUT values and grids; no data,
% grid, or interpolation convention is changed.
if ~isfield(lut,'schema_version') || lut.schema_version<2 || ...
        ~isfield(lut,'left_wrench')
    return
end
if isfield(lut,'spline_cache') && isfield(lut.spline_cache,'components')
    return
end
grids = {lut.grid.f_Hz(:).',lut.grid.delta_p_rad(:).', ...
    lut.grid.delta_y_rad(:).'};
cache = struct;
cache.grids = grids;
cache.components = cell(6,1);
cache.schema_version = 1;
for component=1:6
    cache.components{component} = prepare_tensor_spline3_cache( ...
        grids,lut.left_wrench(:,:,:,component));
end
lut.spline_cache = cache;
end
