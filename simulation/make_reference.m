function reference = make_reference(scenario,cfg,root)
%MAKE_REFERENCE Load a final trajectory written by the planner.
%
% The final files are a time re-parameterisation of the planner paths, so
% no planner NLP is solved here.  The helper reads the explicit
% *_trajectory_final.csv files, which keeps the tracking entry point
% independent of how they were produced.

arguments
    scenario (1,1) string {mustBeMember(scenario,["figure8","spiral","sphere","wall","hoop"])}
    cfg (1,1) struct
    root (1,1) string = string(fileparts(mfilename('fullpath')))
end

csv_path = fullfile(root,'..','planner','results', ...
    scenario+'_trajectory_final.csv');
assert(isfile(csv_path),'Final trajectory is missing: %s',csv_path);
d = readtable(csv_path,'TextType','string');
required = {'t','x','y','z','vx','vy','vz','ax','ay','az', ...
    'jx','jy','jz','psi','psidot'};
assert(all(ismember(required,d.Properties.VariableNames)), ...
    'Final trajectory is missing one or more flat-output columns.');

t = double(d.t(:));
assert(numel(t)>=2 && all(isfinite(t)) && all(diff(t)>0), ...
    'Final trajectory time column must be finite and strictly increasing.');
p = [double(d.x(:)),double(d.y(:)),double(d.z(:))].';
v = [double(d.vx(:)),double(d.vy(:)),double(d.vz(:))].';
a = [double(d.ax(:)),double(d.ay(:)),double(d.az(:))].';
j = [double(d.jx(:)),double(d.jy(:)),double(d.jz(:))].';
psi = unwrap(double(d.psi(:))).';
psidot = double(d.psidot(:)).';

% Append a constant prediction tail without modifying the final file.  The
% tracking code requires Np*Ts look-ahead samples after the task endpoint.
duration_s = t(end);
Ts = double(cfg.predictor.sample_time);
% The wall reference used floor(T/Ts); the other three have durations that
% are exact multiples of Ts, so round was equivalent there.
if scenario=="wall"
    target_steps = floor(duration_s/Ts+1e-12);
else
    target_steps = round(duration_s/Ts);
end
tail_steps = double(cfg.predictor.horizon);
control_time = (0:(target_steps+tail_steps))*Ts;
tail_end = control_time(end);
assert(t(end)<=tail_end+1e-9, ...
    'Final trajectory endpoint exceeds its prediction tail.');
if t(end)<tail_end-1e-12
    t = [t;tail_end]; %#ok<AGROW>
    p = [p,p(:,end)]; %#ok<AGROW>
    v = [v,v(:,end)]; %#ok<AGROW>
    a = [a,a(:,end)]; %#ok<AGROW>
    j = [j,j(:,end)]; %#ok<AGROW>
    psi = [psi,psi(end)]; %#ok<AGROW>
    psidot = [psidot,0]; %#ok<AGROW>
else
    assert(abs(t(end)-tail_end)<=1e-9, ...
        'Final trajectory endpoint is inconsistent with control horizon.');
end

reference = flat_outputs_to_reference(t,p,v,a,j,psi,psidot, ...
    cfg.plant.gravity);
reference.scenario = char(scenario);
reference.source = 'Planner final trajectory; fixed path time parameterisation';
reference.source_file = char(csv_path);
reference.simulation_duration_s = duration_s;
reference.control_time = control_time(:);
reference.control_state = zeros(12,numel(control_time));
for k = 1:12
    reference.control_state(k,:) = interp1(reference.time,reference.state(k,:), ...
        control_time,'pchip','extrap');
end
reference.control_acceleration = zeros(3,numel(control_time));
for k = 1:3
    reference.control_acceleration(k,:) = interp1(reference.time, ...
        reference.acceleration(k,:),control_time,'pchip','extrap');
end
reference.control_heading = interp1(reference.time,reference.heading, ...
    control_time,'pchip','extrap');
reference.final_target_steps = target_steps;
reference.final_tail_steps = tail_steps;
reference.final_tail_end_s = tail_end;
reference.final_requested_duration_s = requested_duration(scenario);
end

function duration_s = requested_duration(scenario)
switch scenario
    case "figure8", duration_s = 37.50;
    case "spiral", duration_s = 25.50;
    case "sphere", duration_s = 15.00;
    case "wall", duration_s = 27.5413;
    case "hoop", duration_s = 40.00;
end
end
