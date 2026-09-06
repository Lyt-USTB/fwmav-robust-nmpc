function [x_bar,diagnostic] = wingbeat_average_state(state_history)
%WINGBEAT_AVERAGE_STATE Chordal SO(3) mean and arithmetic slow-state mean.
%
% The attitude is never averaged in Euler coordinates.  Each sample is
% first mapped to SO(3); the arithmetic matrix mean is then projected onto
% the nearest proper rotation by SVD.

assert(size(state_history,1)>=12 && ~isempty(state_history), ...
    'State history must contain at least one 12-state sample.');
state_history = state_history(1:12,:);
sample_count = size(state_history,2);
x_bar = zeros(12,1);
arithmetic_rows = [1:6,10:12];
x_bar(arithmetic_rows) = mean(state_history(arithmetic_rows,:),2);

rotation_mean = zeros(3);
for sample = 1:sample_count
    rotation_mean = rotation_mean+rotation_body_to_global( ...
        state_history(7:9,sample));
end
rotation_mean = rotation_mean/sample_count;
[U,~,V] = svd(rotation_mean);
orientation_sign = sign(det(U*V'));
if orientation_sign==0
    orientation_sign = 1;
end
R_bar = U*diag([1,1,orientation_sign])*V';
x_bar(7:9) = rotation_to_zyx(R_bar);

if nargout>1
    diagnostic.sample_count = sample_count;
    diagnostic.rotation_matrix = R_bar;
    diagnostic.orthogonality_error = norm(R_bar'*R_bar-eye(3),'fro');
    diagnostic.determinant = det(R_bar);
end
end
