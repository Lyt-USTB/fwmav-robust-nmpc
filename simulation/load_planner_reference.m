function reference = load_planner_reference(scenario,cfg)
%LOAD_PLANNER_REFERENCE Load and reconstruct sphere or wall reference CSV.

arguments
    scenario (1,1) string {mustBeMember(scenario,["sphere","wall"])}
    cfg struct
end
root = fileparts(mfilename('fullpath'));
csv_path = fullfile(root,'..','planner','results', ...
    scenario+'_trajectory_dense.csv');
assert(isfile(csv_path),'Planner reference not found: %s',csv_path);
data = readtable(csv_path);
required = {'t','x','y','z','vx','vy','vz','ax','ay','az', ...
    'jx','jy','jz','psi','psidot'};
assert(all(ismember(required,data.Properties.VariableNames)), ...
    'Planner CSV does not contain all required flat-output columns.');

native = flat_outputs_to_reference(data.t, ...
    [data.x,data.y,data.z]',[data.vx,data.vy,data.vz]', ...
    [data.ax,data.ay,data.az]',[data.jx,data.jy,data.jz]', ...
    unwrap(data.psi)',data.psidot',cfg.plant.gravity);
sample_time = cfg.predictor.sample_time;
control_time = (data.t(1):sample_time:data.t(end))';
state = zeros(12,numel(control_time));
for state_index = 1:12
    state(state_index,:) = interp1(native.time,native.state(state_index,:), ...
        control_time,'pchip')';
end
control_acceleration = zeros(3,numel(control_time));
for axis = 1:3
    control_acceleration(axis,:) = interp1(native.time, ...
        native.acceleration(axis,:),control_time,'pchip')';
end
control_heading = interp1(native.time,native.heading,control_time,'pchip')';
reference = native;
reference.scenario = char(scenario);
reference.source_file = csv_path;
reference.control_time = control_time;
reference.control_state = state;
reference.control_acceleration = control_acceleration;
reference.control_heading = control_heading;
end
