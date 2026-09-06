function [lam_x,lam_g,ok] = shift_nmpc_warm_duals(warm,controller)
%SHIFT_NMPC_WARM_DUALS Shift IPOPT duals with the receding-horizon guess.
% The state/input primal blocks are shifted exactly as in
% make_nmpc_initial_guess.  The initial equality multiplier is retained;
% the dynamics blocks follow the shifted state trajectory and the terminal
% block is repeated.  A dimension check makes a malformed dual pair fall
% back to a primal-only start rather than changing the NLP.
lam_x = [];
lam_g = [];
ok = false;
try
    if ~isfield(warm,'lam_x') || ~isfield(warm,'lam_g')
        return
    end
    lam_x_old = double(warm.lam_x(:));
    lam_g_old = double(warm.lam_g(:));
    if ~isfield(controller,'nZ'), controller.nZ = 0; end
    if ~isfield(controller,'discrete_substeps'), controller.discrete_substeps = 1; end
    nS = 0;
    if isfield(controller,'nS'), nS = controller.nS; end
    if numel(lam_x_old) ~= controller.nX+controller.nZ+controller.nU+nS ...
            || numel(lam_g_old) ~= numel(controller.lbg)
        return
    end
    if any(~isfinite(lam_x_old)) || any(~isfinite(lam_g_old))
        return
    end

    lam_x_state = reshape(lam_x_old(1:controller.nX), ...
        controller.nx,controller.Np+1);
    lam_x_input = reshape(lam_x_old(controller.nX+controller.nZ+1:end), ...
        controller.nu,controller.Np);
    if controller.nZ>0
        z_start = controller.nX+1;
        z_stop = controller.nX+controller.nZ;
        lam_x_z = reshape(lam_x_old(z_start:z_stop),controller.nx, ...
            (controller.discrete_substeps-1)*controller.Np);
    else
        lam_x_z = zeros(controller.nx,0);
    end
    lam_x = reshape([lam_x_state(:,2:end),lam_x_state(:,end)],[],1);
    if controller.nZ>0
        shifted_z = zeros(size(lam_x_z));
        for k=1:controller.Np
            old_k = min(k+1,controller.Np);
            shifted_z(:,(k-1)*(controller.discrete_substeps-1)+(1:controller.discrete_substeps-1)) = ...
                lam_x_z(:,(old_k-1)*(controller.discrete_substeps-1)+(1:controller.discrete_substeps-1));
        end
        lam_x = [lam_x;shifted_z(:)];
    end
    lam_x = [lam_x;reshape([lam_x_input(:,2:end),lam_x_input(:,end)],[],1)];
    if nS>0
        lam_x_s = reshape(lam_x_old(controller.nX+controller.nZ+controller.nU+(1:nS)), ...
            controller.nu,controller.Np);
        lam_x = [lam_x;reshape([lam_x_s(:,2:end),lam_x_s(:,end)],[],1)];
    end

    % The constraint multipliers have two blocks: dynamic equalities first,
    % followed by the input-rate inequalities.  Shift both blocks; the old
    % implementation reshaped the complete vector as if the rate block did
    % not exist, which made IPOPT fallback fail before it was called.
    n_dynamic = controller.n_dynamic_constraints;
    n_rate = numel(controller.lbg)-n_dynamic;
    lam_g_dyn = lam_g_old(1:n_dynamic);
    lam_g_rate = lam_g_old(n_dynamic+1:end);
    nsub = controller.discrete_substeps;
    lam_g_block = reshape(lam_g_dyn,controller.nx,1+nsub*controller.Np);
    shifted_g = zeros(size(lam_g_block));
    shifted_g(:,1) = lam_g_block(:,2);
    for k=1:controller.Np
        old_k = min(k+1,controller.Np);
        old_idx = 2+(old_k-1)*nsub+(0:nsub-1);
        new_idx = 2+(k-1)*nsub+(0:nsub-1);
        shifted_g(:,new_idx) = lam_g_block(:,old_idx);
    end
    if n_rate > 0
        if isfield(controller,'rate_constraints_soft_enabled') && ...
                logical(controller.rate_constraints_soft_enabled)
            nphys = controller.n_rate_physical_constraints;
            low_block = reshape(lam_g_rate(1:nphys),controller.nu,controller.Np);
            high_block = reshape(lam_g_rate(nphys+(1:nphys)),controller.nu,controller.Np);
            shifted_low = [low_block(:,2:end),low_block(:,end)];
            shifted_high = [high_block(:,2:end),high_block(:,end)];
            lam_g = [shifted_g(:);shifted_low(:);shifted_high(:)];
        else
            lam_g_rate_block = reshape(lam_g_rate,controller.nu,controller.Np);
            shifted_rate = [lam_g_rate_block(:,2:end),lam_g_rate_block(:,end)];
            lam_g = [shifted_g(:);shifted_rate(:)];
        end
    else
        lam_g = shifted_g(:);
    end
    assert(numel(lam_g) == numel(controller.lbg), ...
        'shift_nmpc_warm_duals: shifted multiplier length mismatch.');
    ok = true;
catch
    % A malformed warm pair must degrade to primal-only warm start, never
    % abort the control step because of a dual-shift bookkeeping error.
    lam_x = [];
    lam_g = [];
    ok = false;
end
end
