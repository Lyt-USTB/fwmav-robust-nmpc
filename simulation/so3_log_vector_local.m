function v = so3_log_vector_local(R)
%SO3_LOG_VECTOR_LOCAL Local/body rotation vector log(R).
% R maps the measured body frame to the reference body frame.  The output
% is therefore the body-coordinate rotation that brings the measured pose
% to the reference pose.  The small-angle branch is the first-order limit.
assert(isequal(size(R),[3,3]),'SO(3) logarithm requires a 3-by-3 matrix.');
[U,~,V] = svd(double(R));
s = sign(det(U*V'));
if s==0, s=1; end
R = U*diag([1,1,s])*V';
c = min(1,max(-1,(trace(R)-1)/2));
theta = acos(c);
sk = [R(3,2)-R(2,3); R(1,3)-R(3,1); R(2,1)-R(1,2)];
if theta < 1e-10
    v = 0.5*sk;
elseif pi-theta < 1e-7
    [Ve,De] = eig((R+eye(3))/2);
    [~,i] = max(real(diag(De)));
    axis = real(Ve(:,i));
    v = theta*axis/max(norm(axis),eps);
else
    v = theta/(2*sin(theta))*sk;
end
end
