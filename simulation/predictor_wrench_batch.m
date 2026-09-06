function wrench = predictor_wrench_batch(cfg,U,source)
%PREDICTOR_WRENCH_BATCH Exact batch evaluation of the predictor Gamma6 map.
if nargin<3 || isempty(source), source = "unknown"; end
switch lower(string(cfg.predictor.model_type))
    case "gamma6"
        wrench=cfg.predictor.aero_scale_ratio*gamma6_lookup_batch( ...
            cfg.predictor.lut,U,source);
    otherwise
        error('Batch predictor is implemented only for Gamma6.');
end
end
