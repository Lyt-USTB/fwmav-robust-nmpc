function out = gamma6_domain_monitor(action,lut,U,source)
%GAMMA6_DOMAIN_MONITOR Count out-of-domain Gamma6 queries.
% The monitor is separate from interpolation and never clamps,
% extrapolates, or otherwise changes a query.

persistent state
if isempty(state)
    state = empty_state();
end
if nargin<1 || isempty(action), action = "snapshot"; end
action = lower(string(action));

switch action
    case "reset"
        state = empty_state();
        out = state;
        return
    case "set_log_path"
        assert(nargin>=2 && (ischar(lut) || isstring(lut)), ...
            'set_log_path requires a file path.');
        state.domain_event_log_path = char(string(lut));
        out = state;
        return
    case "set_control_step"
        assert(nargin>=2 && isnumeric(lut) && isscalar(lut), ...
            'set_control_step requires a scalar step number.');
        state.current_control_step = double(lut);
        out = state;
        return
    case "record"
        if nargin<4 || isempty(source), source = "unknown"; end
        source = lower(string(source));
        if nargin<3 || isempty(U)
            out = state;
            return
        end
        U = double(U);
        if isvector(U), U = reshape(U,4,[]); end
        assert(size(U,1)==4,'Gamma6 monitor query must be 4-by-N.');
        [lower_bound,upper_bound] = lut_bounds(lut);
        outside = any(U < lower_bound | U > upper_bound,1);
        n = size(U,2);
        state.total_query_count = state.total_query_count+n;
        state.out_of_domain_count = state.out_of_domain_count+sum(outside);
        source_field = source_key(source);
        state.source_query_count.(source_field) = ...
            state.source_query_count.(source_field)+n;
        state.source_out_of_domain_count.(source_field) = ...
            state.source_out_of_domain_count.(source_field)+sum(outside);
        first = find(outside,1,'first');
        if isempty(state.first_out_of_domain_input) && ~isempty(first)
            state.first_out_of_domain_input = U(:,first);
            state.first_out_of_domain_source = source;
        end
        if any(outside)
            append_domain_events(state,U,outside,source);
        end
        out = state;
    case "record_ulp_clamp"
        if nargin<4 || isempty(source), source = "unknown"; end
        source = lower(string(source));
        if nargin<3 || isempty(U)
            out = state;
            return
        end
        U = double(U);
        if isvector(U), U = reshape(U,4,[]); end
        assert(size(U,1)==4,'Gamma6 ULP monitor query must be 4-by-N.');
        n = size(U,2);
        state.ulp_clamp_count = state.ulp_clamp_count+n;
        source_field = source_key(source);
        state.source_ulp_clamp_count.(source_field) = ...
            state.source_ulp_clamp_count.(source_field)+n;
        if isempty(state.first_ulp_clamp_input)
            state.first_ulp_clamp_input = U(:,1);
            state.first_ulp_clamp_source = source;
        end
        out = state;
    case "snapshot"
        out = state;
    otherwise
        error('gamma6_domain_monitor:Action','Unknown action %s.',action);
end
end

function state = empty_state()
labels = {'nmpc_prediction','plant','observer','unknown'};
state = struct;
state.total_query_count = 0;
state.out_of_domain_count = 0;
state.ulp_clamp_count = 0;
state.first_out_of_domain_input = [];
state.first_out_of_domain_source = "";
state.first_ulp_clamp_input = [];
state.first_ulp_clamp_source = "";
state.current_control_step = NaN;
state.domain_event_log_path = default_log_path();
state.source_query_count = cell_counts(labels);
state.source_out_of_domain_count = cell_counts(labels);
state.source_ulp_clamp_count = cell_counts(labels);
end

function path = default_log_path()
root = fileparts(fileparts(mfilename('fullpath')));
path = fullfile(root,'results','gamma6_domain_events.csv');
end

function append_domain_events(state,U,outside,source)
path = state.domain_event_log_path;
if isempty(path), return; end
folder = fileparts(path);
if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
need_header = ~isfile(path) || dir(path).bytes==0;
fid = fopen(path,'a');
if fid<0, return; end
cleanup = onCleanup(@()fclose(fid)); %#ok<NASGU>
if need_header
    fprintf(fid,'control_step,source,query_index,f_L_Hz,f_R_Hz,delta_p_rad,delta_y_rad\n');
end
for k=find(outside)
    fprintf(fid,'%.17g,%s,%d,%.17g,%.17g,%.17g,%.17g\n', ...
        state.current_control_step,escape_csv(source),k,U(1,k),U(2,k),U(3,k),U(4,k));
end
end

function s = escape_csv(value)
s = char(string(value));
s = strrep(s,'"','""');
if contains(s,',') || contains(s,'"')
    s = ['"',s,'"'];
end
end

function counts = cell_counts(labels)
counts = struct;
for k=1:numel(labels), counts.(labels{k}) = 0; end
end

function key = source_key(source)
source = lower(string(source));
if contains(source,"nmpc") || contains(source,"predict")
    key = 'nmpc_prediction';
elseif contains(source,"plant")
    key = 'plant';
elseif contains(source,"observer") || contains(source,"dob")
    key = 'observer';
else
    key = 'unknown';
end
end

function [lower_bound,upper_bound] = lut_bounds(lut)
if isfield(lut,'schema_version') && lut.schema_version>=2
    lower_bound = [lut.grid.f_Hz(1);lut.grid.f_Hz(1); ...
        lut.grid.delta_p_rad(1);lut.grid.delta_y_rad(1)];
    upper_bound = [lut.grid.f_Hz(end);lut.grid.f_Hz(end); ...
        lut.grid.delta_p_rad(end);lut.grid.delta_y_rad(end)];
else
    lower_bound = [lut.grid.f_L_Hz(1);lut.grid.f_R_Hz(1); ...
        lut.grid.delta_p_rad(1);lut.grid.delta_y_rad(1)];
    upper_bound = [lut.grid.f_L_Hz(end);lut.grid.f_R_Hz(end); ...
        lut.grid.delta_p_rad(end);lut.grid.delta_y_rad(end)];
end
end
