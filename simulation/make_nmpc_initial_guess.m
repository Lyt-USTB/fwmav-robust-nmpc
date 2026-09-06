function guess = make_nmpc_initial_guess( ...
    controller,x,X_reference,w_hat,warm,initialization)
%MAKE_NMPC_INITIAL_GUESS Construct a rate-feasible multiple-shooting guess.
%
% solve_nmpc_step selects the forward-roll construction for every solve.
% The simpler path stays available for a single-step comparison.

if nargin<5
    warm = struct;
end
if nargin<6 || isempty(initialization)
    initialization = struct;
end
forward_roll_enabled = isfield(initialization,'forward_roll_enabled') && ...
    logical(initialization.forward_roll_enabled);
if isfield(initialization,'u_previous') && ...
        numel(initialization.u_previous)==controller.nu
    u_previous = double(initialization.u_previous(:));
else
    u_previous = double(controller.cfg.input.trim(:));
end
if isfield(initialization,'use_previous_optimal')
    use_previous_optimal = logical(initialization.use_previous_optimal);
else
    use_previous_optimal = isfield(warm,'X') && isfield(warm,'U');
end
Np = controller.Np;
nsub = 1;
if isfield(controller,'discrete_substeps')
    nsub = controller.discrete_substeps;
end
if ~isfield(controller,'nZ')
    controller.nZ = controller.nx*(nsub-1)*Np;
end
if isfield(controller,'substep_time')
    substep_cfg = controller.cfg;
    substep_cfg.predictor.sample_time = controller.substep_time;
else
    substep_cfg = controller.cfg;
end
Z_guess = zeros(controller.nx,controller.nZ/controller.nx);
if isfield(controller,'nS') && controller.nS>0
    S_guess = zeros(controller.nu,Np);
else
    S_guess = zeros(controller.nu,0);
end
if forward_roll_enabled
    % Build the input target from a shifted optimal sequence when one
    % exists, and from the trim command otherwise.  Then rate-limit from
    % the previously applied command and project into the input box.
    if use_previous_optimal && isfield(warm,'U') && ...
            isequal(size(warm.U),[controller.nu,Np])
        U_target = [double(warm.U(:,2:end)),double(warm.U(:,end))];
        source = "shifted_previous_solution";
        input_shifted = true;
        shifted_input_error = 0;
    else
        U_target = repmat(double(controller.cfg.input.trim(:)),1,Np);
        source = "trim_rate_limited_forward_integration";
        input_shifted = false;
        shifted_input_error = NaN;
    end
    U_guess = zeros(controller.nu,Np);
    previous = u_previous;
    if isfield(controller,'rate_constraints_enabled') && ...
            logical(controller.rate_constraints_enabled)
        du_max = double(controller.input_rate_du_max(:));
    else
        du_max = inf(controller.nu,1);
    end
    lo = double(controller.cfg.input.lower(:));
    hi = double(controller.cfg.input.upper(:));
    for k = 1:Np
        delta = U_target(:,k)-previous;
        delta = max(-du_max,min(du_max,delta));
        U_guess(:,k) = min(hi,max(lo,previous+delta));
        previous = U_guess(:,k);
    end
    X_guess = zeros(controller.nx,Np+1);
    X_guess(:,1) = x;
    for k = 1:Np
        wrench_aero_B = predictor_wrench(substep_cfg,U_guess(:,k), ...
            "nmpc_prediction");
        if nsub==1
            X_guess(:,k+1) = predictor_trapezoid_step( ...
                X_guess(:,k),U_guess(:,k),w_hat,substep_cfg, ...
                X_reference(7:9,k),X_reference(7:9,k+1),wrench_aero_B);
        else
            x_left = X_guess(:,k);
            for j = 1:nsub
                alpha_left = (j-1)/nsub;
                alpha_right = j/nsub;
                eta_left = (1-alpha_left)*X_reference(7:9,k) ...
                    + alpha_left*X_reference(7:9,k+1);
                eta_right = (1-alpha_right)*X_reference(7:9,k) ...
                    + alpha_right*X_reference(7:9,k+1);
                x_right = predictor_trapezoid_step( ...
                    x_left,U_guess(:,k),w_hat,substep_cfg, ...
                    eta_left,eta_right,wrench_aero_B);
                if j<nsub
                    Z_guess(:,(k-1)*(nsub-1)+j) = x_right;
                else
                    X_guess(:,k+1) = x_right;
                end
                x_left = x_right;
            end
        end
    end
elseif isfield(warm,'X') && isfield(warm,'U')
    assert(isequal(size(warm.X),[controller.nx,Np+1]), ...
        'Warm-start X has an incompatible horizon.');
    assert(isequal(size(warm.U),[controller.nu,Np]), ...
        'Warm-start U has an incompatible horizon.');
    U_guess = [warm.U(:,2:end),warm.U(:,end)];
    X_guess = [warm.X(:,2:end),warm.X(:,end)];
    source = "shifted_previous_solution";
    input_shifted = true;
    shifted_input_error = norm( ...
        U_guess(:,1:end-1)-warm.U(:,2:end),inf);
else
    U_guess = repmat(controller.cfg.input.trim,1,Np);
    X_guess = zeros(controller.nx,Np+1);
    X_guess(:,1) = x;
    for k = 1:Np
        % The aero wrench is a pure function of the stage input. Reuse the
        % exact value for all substeps of this stage; state-dependent RHS
        % terms remain evaluated at each substep state.
        wrench_aero_B = predictor_wrench(substep_cfg,U_guess(:,k), ...
            "nmpc_prediction");
        if nsub==1
            X_guess(:,k+1) = predictor_trapezoid_step( ...
                X_guess(:,k),U_guess(:,k),w_hat,substep_cfg, ...
                X_reference(7:9,k),X_reference(7:9,k+1),wrench_aero_B);
        else
            x_left = X_guess(:,k);
            for j = 1:nsub
                alpha_left = (j-1)/nsub;
                alpha_right = j/nsub;
                eta_left = (1-alpha_left)*X_reference(7:9,k) ...
                    + alpha_left*X_reference(7:9,k+1);
                eta_right = (1-alpha_right)*X_reference(7:9,k) ...
                    + alpha_right*X_reference(7:9,k+1);
                x_right = predictor_trapezoid_step( ...
                    x_left,U_guess(:,k),w_hat,substep_cfg, ...
                    eta_left,eta_right,wrench_aero_B);
                if j<nsub
                    Z_guess(:,(k-1)*(nsub-1)+j) = x_right;
                else
                    X_guess(:,k+1) = x_right;
                end
                x_left = x_right;
            end
        end
    end
    source = "trim_forward_integration";
    input_shifted = false;
    shifted_input_error = NaN;
end
% For a shifted substep horizon, shift the stored intermediate states along
% with the input intervals.  If an older result does not contain Z, the
% cold-style substep integration below supplies a consistent replacement.
if ~forward_roll_enabled && nsub>1 && input_shifted && isfield(warm,'Z') && ...
        isequal(size(warm.Z),size(Z_guess))
    old_Z = warm.Z;
    for k = 1:Np
        old_k = min(k+1,Np);
        Z_guess(:,(k-1)*(nsub-1)+(1:nsub-1)) = ...
            old_Z(:,(old_k-1)*(nsub-1)+(1:nsub-1));
    end
elseif ~forward_roll_enabled && nsub>1 && input_shifted
    % Rebuild intermediate nodes from the shifted boundary-state guess.
    for k = 1:Np
        x_left = X_guess(:,k);
        wrench_aero_B = predictor_wrench(substep_cfg,U_guess(:,k), ...
            "nmpc_prediction");
        for j = 1:nsub-1
            alpha_left = (j-1)/nsub;
            alpha_right = j/nsub;
            eta_left = (1-alpha_left)*X_reference(7:9,k) ...
                + alpha_left*X_reference(7:9,k+1);
            eta_right = (1-alpha_right)*X_reference(7:9,k) ...
                + alpha_right*X_reference(7:9,k+1);
            x_right = predictor_trapezoid_step( ...
                x_left,U_guess(:,k),w_hat,substep_cfg, ...
                eta_left,eta_right,wrench_aero_B);
            Z_guess(:,(k-1)*(nsub-1)+j) = x_right;
            x_left = x_right;
        end
    end
end

% The measured current state is authoritative for every initial guess.
% There is no candidate selection; the controller still exports the
% objective function, for logging only.
X_guess(:,1) = x;
if isfield(controller,'rate_constraints_soft_enabled') && ...
        logical(controller.rate_constraints_soft_enabled)
    % Keep the initial point explicitly feasible for the softened rate block.
    previous = u_previous;
    du_guess = zeros(controller.nu,Np);
    for k = 1:Np
        du_guess(:,k) = U_guess(:,k)-previous;
        previous = U_guess(:,k);
    end
    S_guess = max(abs(du_guess)-double(controller.input_rate_du_max(:)),0);
end
guess.X = X_guess;
guess.Z = Z_guess;
guess.U = U_guess;
guess.S = S_guess;
guess.decision = [X_guess(:);Z_guess(:);U_guess(:);S_guess(:)];
guess.source = source;
guess.input_shifted = input_shifted;
guess.shifted_input_error = shifted_input_error;
lower_margin = U_guess-controller.cfg.input.lower;
upper_margin = controller.cfg.input.upper-U_guess;
guess.minimum_input_bound_margin = min( ...
    [lower_margin(:);upper_margin(:)]);
guess.maximum_trim_input_error = max(abs( ...
    U_guess-controller.cfg.input.trim),[],'all');
end
