function solution = solve_gamma6_lut_trim( ...
    lut,mass,gravity,input_lower,input_upper,initial_command)
%SOLVE_GAMMA6_LUT_TRIM Self-consistent bounded six-wrench least squares.
%
% Force and moment residuals cannot be combined dimensionally in raw SI
% units, so both are normalised: mg for forces and 0.01 N*m for moments.

target = [0;0;mass*gravity;0;0;0];
normalization = [mass*gravity*ones(3,1);0.01*ones(3,1)];
objective = @(u) normalized_residual( ...
    lut,u,target,normalization);
options = optimoptions('lsqnonlin','Display','off', ...
    'SpecifyObjectiveGradient',true,'FunctionTolerance',1e-14, ...
    'StepTolerance',1e-14,'OptimalityTolerance',1e-12, ...
    'MaxIterations',500,'MaxFunctionEvaluations',5000);
[command,normalized_norm_squared,normalized_value,exitflag,output] = ...
    lsqnonlin(objective,initial_command,input_lower,input_upper,options);
assert(exitflag>0,'Gamma6 LUT self-trim least-squares solve failed.');
wrench = gamma6_lookup(lut,command);
solution.command = command(:);
solution.target_wrench = target;
solution.wrench = wrench;
solution.residual = wrench-target;
solution.normalization = normalization;
solution.normalized_residual = normalized_value;
solution.normalized_norm_squared = normalized_norm_squared;
solution.exitflag = exitflag;
solution.output = output;
solution.weighting = 'forces/mg; moments/0.01_Nm';
end

function [value,jacobian] = normalized_residual( ...
    lut,u,target,normalization)
[wrench,wrench_jacobian] = gamma6_lookup(lut,u);
value = (wrench-target)./normalization;
if nargout>1
    jacobian = wrench_jacobian./normalization;
end
end
