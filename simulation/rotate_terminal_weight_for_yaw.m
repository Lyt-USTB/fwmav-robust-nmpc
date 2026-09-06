function P_psi = rotate_terminal_weight_for_yaw(P_zero,psi)
%ROTATE_TERMINAL_WEIGHT_FOR_YAW Apply the prescribed yaw covariance map.
% P_zero is the existing DARE terminal weight at psi=0.  The state order is
% [p_G; v_G; eta; omega_B], so only the global position/velocity blocks are
% rotated.  No Riccati equation or weight value is changed here.

P_zero = double(P_zero);
psi = double(psi);
assert(isequal(size(P_zero),[12,12]) && all(isfinite(P_zero),'all'), ...
    'P_zero must be a finite 12-by-12 matrix.');
assert(isscalar(psi) && isfinite(psi), ...
    'psi must be a finite scalar.');
Rz = [cos(psi),-sin(psi),0; ...
      sin(psi), cos(psi),0; ...
      0,        0,       1];
T = blkdiag(Rz,Rz,eye(3),eye(3));
P_psi = T*P_zero*T';
P_psi = (P_psi+P_psi')/2;
end
