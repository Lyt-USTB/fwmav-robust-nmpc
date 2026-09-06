function wrench = predictor_wrench(cfg,u,source)
%PREDICTOR_WRENCH Dispatch Gamma6 or fitted Gamma_ref consistently.

if nargin<3 || isempty(source), source = "unknown"; end

switch lower(string(cfg.predictor.model_type))
    case "gamma6"
        wrench = cfg.predictor.aero_scale_ratio ...
            * gamma6_lookup(cfg.predictor.lut,u,source);
    otherwise
        error('Unknown predictor model type: %s',cfg.predictor.model_type);
end
end
