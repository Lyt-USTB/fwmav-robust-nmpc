function inner = build_attitude_inner_loop(cfg,gain_scale)
%BUILD_ATTITUDE_INNER_LOOP Onboard attitude and rate cascade.

arguments
    cfg struct
    gain_scale (1,1) double {mustBePositive} = 1
end
inner.K_att = diag([12,12,6]);
if isfield(cfg,'attitude_inner') && isfield(cfg.attitude_inner,'K_att')
    inner.K_att = cfg.attitude_inner.K_att;
end
inner.so3_error = struct('enabled',true);
if isfield(cfg,'attitude_inner') && ...
        isfield(cfg.attitude_inner,'so3_error') && ...
        isfield(cfg.attitude_inner.so3_error,'enabled')
    inner.so3_error.enabled = logical( ...
        cfg.attitude_inner.so3_error.enabled);
end
if isfield(cfg,'attitude_inner') ...
        && isfield(cfg.attitude_inner,'base_rate_gains_Nms_per_rad')
    inner.base_gains_Nms_per_rad = ...
        cfg.attitude_inner.base_rate_gains_Nms_per_rad(:);
elseif isfield(cfg,'rate_inner') ...
        && isfield(cfg.rate_inner,'base_gains_Nms_per_rad')
    inner.base_gains_Nms_per_rad = ...
        cfg.rate_inner.base_gains_Nms_per_rad(:);
else
    inner.base_gains_Nms_per_rad = [1.2e-3;2.0e-3;1.5e-3];
end
inner.gain_scale = gain_scale;
inner.K_omega = diag(gain_scale*inner.base_gains_Nms_per_rad);
inner.effectiveness = load_trim_effectiveness;
inner.input_lower = cfg.input.lower;
inner.input_upper = cfg.input.upper;
inner.sample_time_s = cfg.plant.integration_step;
inner.architecture = 'Attitude-rate cascade';
end
