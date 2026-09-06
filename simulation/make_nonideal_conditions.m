function nonideal = make_nonideal_conditions(cfg,enabled,gust_window_s)
%MAKE_NONIDEAL_CONDITIONS Independent nonideality switches.

arguments
    cfg struct
    enabled struct = struct
    gust_window_s (1,2) double = [inf,inf]
end
names = {'periodic_airflow','step_gust','sensor_noise','param_mismatch'};
for index = 1:numel(names)
    name = names{index};
    if isfield(enabled,name)
        nonideal.(name) = logical(enabled.(name));
    else
        nonideal.(name) = false;
    end
end
% Default disturbance amplitudes.
default_periodic_airflow_amplitude_mps = 0.15;      % m/s
default_periodic_airflow_frequency_Hz = 0.25;       % Hz
default_gust_velocity_G_mps = [0.8;0.5;0.0];        % global frame, m/s
default_sensor_sigma = [ ...
    0.003*ones(3,1); ...                             % position [m]
    0.01*ones(3,1);  ...                             % velocity [m/s]
    deg2rad(0.3)*ones(3,1); ...                      % attitude [rad]
    deg2rad(1)*ones(3,1)];                           % angular rate [rad/s]
% An empty override keeps the defaults above; an override may replace the
% airflow values only.
override = struct;
if isfield(cfg,'nonideal_override') && ...
        isstruct(cfg.nonideal_override)
    override = cfg.nonideal_override;
end
if isfield(override,'periodic_airflow_amplitude_mps')
    default_periodic_airflow_amplitude_mps = ...
        double(override.periodic_airflow_amplitude_mps);
end
if isfield(override,'periodic_airflow_frequency_Hz')
    default_periodic_airflow_frequency_Hz = ...
        double(override.periodic_airflow_frequency_Hz);
end
if isfield(override,'gust_velocity_G_mps')
    default_gust_velocity_G_mps = double(override.gust_velocity_G_mps(:));
end
assert(isscalar(default_periodic_airflow_amplitude_mps) && ...
    isfinite(default_periodic_airflow_amplitude_mps) && ...
    default_periodic_airflow_amplitude_mps>=0, ...
    'Periodic airflow amplitude override must be finite and nonnegative.');
assert(isscalar(default_periodic_airflow_frequency_Hz) && ...
    isfinite(default_periodic_airflow_frequency_Hz) && ...
    default_periodic_airflow_frequency_Hz>0, ...
    'Periodic airflow frequency override must be finite and positive.');
assert(numel(default_gust_velocity_G_mps)==3 && ...
    all(isfinite(default_gust_velocity_G_mps)), ...
    'Gust velocity override must have three finite components.');
nonideal.periodic_airflow_amplitude_mps = ...
    default_periodic_airflow_amplitude_mps;
nonideal.periodic_airflow_frequency_Hz = ...
    default_periodic_airflow_frequency_Hz;
nonideal.gust_velocity_G_mps = default_gust_velocity_G_mps;
nonideal.gust_start_s = gust_window_s(1);
nonideal.gust_end_s = gust_window_s(2);
nonideal.sensor_sigma = default_sensor_sigma;
end
