function psi_out = unwrap_yaw_to_branch(psi_in,psi_anchor)
%UNWRAP_YAW_TO_BRANCH Put a yaw angle on the branch nearest an anchor.
%   The atan2 form is intentional: unlike a modulo operation it has no
%   explicit endpoint branch arithmetic and is well behaved at +/- pi.
psi_out = psi_anchor + atan2(sin(psi_in-psi_anchor),cos(psi_in-psi_anchor));
end
