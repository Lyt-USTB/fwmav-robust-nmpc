function gamma = build_casadi_gamma6(lut,scale_ratio,name_suffix)
%BUILD_CASADI_GAMMA6 CasADi LUT with spline/linear AD Jacobian.

arguments
    lut struct
    scale_ratio (1,1) double = 1.0
    name_suffix (1,1) string = "default"
end
import casadi.*
if isfield(lut,'schema_version') && lut.schema_version>=2
    gamma = build_wing_pair_spline(lut,scale_ratio,name_suffix);
    return
end
grids = {lut.grid.f_L_Hz(:),lut.grid.f_R_Hz(:), ...
    lut.grid.delta_p_rad(:),lut.grid.delta_y_rad(:)};
u = MX.sym('u',4,1);
wrench = MX.zeros(6,1);
interpolants = cell(6,1);
for component = 1:6
    values = lut.wrench(:,:,:,:,component);
    interpolants{component} = interpolant( ...
        sprintf('gamma6_%s_%d',char(name_suffix),component), ...
        'linear',grids,values(:));
    wrench(component) = scale_ratio*interpolants{component}(u);
end
gamma.function = Function(sprintf('Gamma6_%s',char(name_suffix)), ...
    {u},{wrench},{'u'},{'wrench'});
gamma.jacobian = Function(sprintf('Gamma6Jac_%s',char(name_suffix)), ...
    {u},{jacobian(wrench,u)},{'u'},{'dw_du'});
gamma.interpolants = interpolants;
gamma.grids = grids;
end

function gamma = build_wing_pair_spline(lut,scale_ratio,name_suffix)
import casadi.*
grids = {lut.grid.f_Hz(:),lut.grid.delta_p_rad(:), ...
    lut.grid.delta_y_rad(:)};
u = MX.sym('u',4,1);
left_query = [u(1);u(3);u(4)];
right_source_query = [u(2);u(3);-u(4)];
parity = DM(lut.right_from_left.wrench_parity(:));
wrench = MX.zeros(6,1);
interpolants = cell(6,1);
options.algorithm = 'not_a_knot';
options.degree = [3,3,3];
for component = 1:6
    values = lut.left_wrench(:,:,:,component);
    interpolants{component} = interpolant( ...
        sprintf('gamma6_left_%s_%d',char(name_suffix),component), ...
        'bspline',grids,values(:),options);
    left = interpolants{component}(left_query);
    right_source = interpolants{component}(right_source_query);
    wrench(component) = scale_ratio*(left+parity(component)*right_source);
end
gamma.function = Function(sprintf('Gamma6_%s',char(name_suffix)), ...
    {u},{wrench},{'u'},{'wrench'});
gamma.jacobian = Function(sprintf('Gamma6Jac_%s',char(name_suffix)), ...
    {u},{jacobian(wrench,u)},{'u'},{'dw_du'});
gamma.interpolants = interpolants;
gamma.grids = grids;
gamma.interpolation_method = 'tensor not-a-knot cubic bspline';
end
