function controller = build_pid_controller(cfg)
%BUILD_PID_CONTROLLER Build the rebuilt three-level physical PID controller.
%   The active cascade is position -> attitude -> torque.  All gains are
%   dimensional simulation gains; actuator allocation uses the corrected
%   physical Gamma6 effectiveness map.

arguments
    cfg (1,1) struct
end

root = fileparts(mfilename('fullpath'));
calibration_directory = fullfile(root,'..','data','calibration');
trim = readtable(fullfile(calibration_directory,'local_effectiveness_trim.csv'));
effectiveness = load_trim_effectiveness();

assert(height(trim)>=1, 'The trim table must contain one row.');
required_trim = {'fL_Hz','fR_Hz','deltaP_rad','deltaY_rad', ...
    'Fz_N','TauX_Nm','TauY_Nm','TauZ_Nm'};
assert(all(ismember(required_trim,trim.Properties.VariableNames)), ...
    'The physical trim table is missing a required column.');

controller.name = 'PID';
controller.cfg = cfg;
controller.effectiveness = effectiveness.G_physical;
controller.effectiveness_source = effectiveness.source;
controller.effectiveness_definition = effectiveness.definition;
controller.allocation_pseudoinverse = effectiveness.pseudoinverse;
controller.allocation_coordinates = 'physical_[Hz_Hz_rad_rad]';
controller.input_units = effectiveness.input_units;
controller.input_trim = [trim.fL_Hz(1);trim.fR_Hz(1); ...
    trim.deltaP_rad(1);trim.deltaY_rad(1)];
controller.output_trim = [trim.Fz_N(1);trim.TauX_Nm(1); ...
    trim.TauY_Nm(1);trim.TauZ_Nm(1)];

% Position level: position and velocity errors to a desired translational
% acceleration, with a bounded position integral.
controller.position.Kp = 10.4742*eye(3);
controller.position.Kd = 12.42*eye(3);
controller.position.Ki = 0*eye(3);
controller.position.input_units = 'm_and_m_per_s';
controller.position.output_units = 'm_per_s2';

% Attitude level: SO(3) rotation error and body-rate error to a physical
% body torque.
controller.attitude.Kp = diag([0.060,0.090,0.0525]);
controller.attitude.Kd = diag([0.006,0.009,0.006]);
controller.attitude.Ki = diag([0.003,0.003,0.00225]);
controller.attitude.input_units = 'local_so3_and_rad_per_s';
controller.attitude.output_units = 'N_m';

controller.integral_limit.position = [33;33;33];
controller.integral_limit.attitude = deg2rad([30;30;45]);
controller.pid_rebuild = struct( ...
    'enabled',true, ...
    'structure','position -> attitude -> torque', ...
    'sample_time_s',double(cfg.predictor.sample_time), ...
    'state_source','20-Hz double-notch cycle-average state');
controller.tuning_status = 'tuned_pid';
end
