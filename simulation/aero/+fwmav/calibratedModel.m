function model = calibratedModel()
%CALIBRATEDMODEL The blade-element model with its axial scale calibrated.

model = fwmav.makeNimblePlusModel();
model.aeroScale = 0.77809902092036543;
model.hoverFrequency = 13.139199961939598;
model.calibration.source = ...
    'Blade-element convergence study; axial scale fitted to published bench data';
model.calibration.publicBenchRMSE_N = 0.091474;
model.calibration.publicBenchR2 = 0.971062;
end
