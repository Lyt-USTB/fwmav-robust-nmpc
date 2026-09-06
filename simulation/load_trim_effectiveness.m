function effectiveness = load_trim_effectiveness
%LOAD_TRIM_EFFECTIVENESS Independent-window map in physical actuator units.
% G_normalized serves the PID baseline; the cascade allocator consumes
% G_physical, whose columns are [Hz Hz rad rad].

root = fileparts(mfilename('fullpath'));
calibration_directory = fullfile(root,'..','data','calibration');
independent_path = fullfile(calibration_directory, ...
    'effectiveness_independent_window.csv');
physical_path = fullfile(calibration_directory, ...
    'effectiveness_physical_chordneg.csv');
assert(isfile(independent_path), ...
    'Independent-window effectiveness table is missing.');
assert(isfile(physical_path), ...
    'Physical effectiveness table is missing.');
table_data = readtable(independent_path,'TextType','string', ...
    'VariableNamingRule','preserve');
physical_data = readtable(physical_path,'TextType','string', ...
    'VariableNamingRule','preserve','Delimiter',',', ...
    'ReadVariableNames',true);
trim_data = readtable(fullfile(calibration_directory, ...
    'local_effectiveness_trim.csv'));
domain_data = readtable(fullfile(calibration_directory, ...
    'local_effectiveness_domain.csv'));
output_names = ["F_z","tau_x","tau_y","tau_z"];
input_names = ["c_L","c_R","c_p","c_y"];
physical_input_names = ["f_L_Hz","f_R_Hz","delta_p_rad","delta_y_rad"];
G = zeros(4,4);
G_physical = zeros(4,4);
for output_index = 1:4
    for input_index = 1:4
        match = table_data.Output==output_names(output_index) ...
            & table_data.Input==input_names(input_index);
        assert(nnz(match)==1, ...
            'Table-IV effectiveness entry is missing or duplicated.');
        G(output_index,input_index) = ...
            table_data.IndependentWindowFit(match);
        match_physical = physical_data.Output==output_names(output_index) ...
            & physical_data.Input==physical_input_names(input_index);
        assert(nnz(match_physical)==1, ...
            'Physical effectiveness entry is missing or duplicated.');
        G_physical(output_index,input_index) = ...
            physical_data.Effectiveness(match_physical);
    end
end

model = fwmav.calibratedModel();
c_trim = trim_data.cL(1);
h_c = 1e-6;
df_dc = (fwmav.frequencyFromNormalizedCommand(c_trim+h_c,model) ...
    -fwmav.frequencyFromNormalizedCommand(c_trim-h_c,model))/(2*h_c);
normalized_command_scaling = ...
    diag([df_dc,df_dc,deg2rad(15),deg2rad(15)]);
% Allocation is performed directly in physical actuator units.
effectiveness.G = G_physical;
effectiveness.G_physical = G_physical;
effectiveness.G_normalized = G;
effectiveness.pseudoinverse = pinv(G_physical);
effectiveness.normalized_to_physical = eye(4);
effectiveness.normalized_command_scaling = normalized_command_scaling;
effectiveness.input_units = ["Hz","Hz","rad","rad"];
effectiveness.input_names_physical = ["f_L_Hz","f_R_Hz", ...
    "delta_p_rad","delta_y_rad"];
effectiveness.c_trim = [c_trim;c_trim;0;0];
effectiveness.df_dc_Hz = df_dc;
effectiveness.condition_number = cond(G_physical);
effectiveness.normalized_fit_condition_number = cond(G);
domain_half = (domain_data.NormalizedUpper-domain_data.NormalizedLower)/2;
output_scale = [model.forceScale;repmat(model.momentScale,3,1)];
effectiveness.normalized_condition_number = cond( ...
    diag(1./output_scale)*G_physical*normalized_command_scaling*diag(domain_half));
effectiveness.output_names = output_names;
effectiveness.input_names = input_names;
effectiveness.source = physical_path;
effectiveness.normalized_source = independent_path;
effectiveness.definition = 'Independent-wing-window least-squares fit, physical actuator coordinates';
end
