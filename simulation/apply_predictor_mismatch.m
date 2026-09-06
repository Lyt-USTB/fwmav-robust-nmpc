function cfg_mismatch = apply_predictor_mismatch(cfg)
%APPLY_PREDICTOR_MISMATCH Change predictor/observer parameters only.

cfg_mismatch = cfg;
cfg_mismatch.predictor.mass = cfg.plant.mass ...
    * cfg.nonideal.param_mismatch.mass_ratio;
cfg_mismatch.predictor.inertia = cfg.plant.inertia ...
    * cfg.nonideal.param_mismatch.inertia_ratio;
cfg_mismatch.predictor.aero_scale_ratio = ...
    cfg.nonideal.param_mismatch.kappa_ratio;
end
