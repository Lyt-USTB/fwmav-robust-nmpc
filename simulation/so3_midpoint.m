function R_mid = so3_midpoint(R_a,R_b)
%SO3_MIDPOINT Midpoint of two rotations through a local SO(3) increment.
%
% This is the attitude operation the comb filter uses.  It avoids
% Euler-angle averaging: the relative rotation R_a' * R_b is mapped to its
% rotation vector, halved, and composed back onto R_a.

assert(isequal(size(R_a),[3,3]) && isequal(size(R_b),[3,3]), ...
    'SO(3) midpoint inputs must be 3-by-3.');
R_a = project_rotation(R_a);
R_b = project_rotation(R_b);
R_relative = project_rotation(R_a'*R_b);
rotation_vector = so3_log_vector(R_relative);
R_mid = project_rotation(R_a*so3_exp_matrix(0.5*rotation_vector));
end

function R = project_rotation(R)
[U,~,V] = svd(double(R));
s = sign(det(U*V'));
if s==0
    s = 1;
end
R = U*diag([1,1,s])*V';
end

function v = so3_log_vector(R)
cos_theta = min(1,max(-1,(trace(R)-1)/2));
theta = acos(cos_theta);
skew_vector = [R(3,2)-R(2,3);R(1,3)-R(3,1);R(2,1)-R(1,2)];
if theta<1e-10
    v = 0.5*skew_vector;
    return
end
if pi-theta<1e-7
    % The comb filter operates in the small-angle regime, but use a stable
    % eigenvector branch so a near-pi input remains well-defined.
    [V,D] = eig((R+eye(3))/2);
    [~,index] = max(real(diag(D)));
    axis = real(V(:,index));
    axis = axis/max(norm(axis),eps);
    v = theta*axis;
else
    v = (theta/(2*sin(theta)))*skew_vector;
end
end

function R = so3_exp_matrix(v)
theta = norm(v);
if theta<1e-12
    K = skew_matrix(v);
    R = eye(3)+K;
    return
end
K = skew_matrix(v/theta);
R = eye(3)+sin(theta)*K+(1-cos(theta))*(K*K);
end

function K = skew_matrix(v)
K = [0,-v(3),v(2);v(3),0,-v(1);-v(2),v(1),0];
end
