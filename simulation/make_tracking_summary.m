function summary_path = make_tracking_summary(results_directory,summary_path)
%MAKE_TRACKING_SUMMARY Index saved runs for make_tracking_figures.
%   Scans RESULTS_DIRECTORY for the .mat files run_tracking_simulation saves
%   and writes one row per run: scene, controller, seed and file name.
%   make_tracking_figures reads that table to find the runs it should draw.
%
%   The table names each run by file name rather than by full path, so it
%   keeps working when the folder is moved and stays plain ASCII whatever
%   the folder is called. The names are resolved against the folder the
%   table itself is in, so the table has to be written there.

arguments
    results_directory (1,1) string = ""
    summary_path (1,1) string = ""
end

root = fileparts(mfilename('fullpath'));
if results_directory == ""
    results_directory = fullfile(root,'results');
end
if summary_path == ""
    summary_path = fullfile(results_directory,'summary_tracking.csv');
end
assert(isfolder(results_directory), ...
    'The results folder was not found: %s',results_directory);
summary_folder = fileparts(char(summary_path));
if isempty(summary_folder)
    summary_folder = pwd;
end
% The reader resolves each name against the folder holding this table, so a
% table written anywhere else would point at files that are not there.
assert(isfolder(summary_folder) && ...
    strcmp(fullpath_of(summary_folder),fullpath_of(results_directory)), ...
    ['The summary has to be written into the results folder it indexes.\n' ...
    '  results: %s\n  summary: %s'], ...
    fullpath_of(results_directory),summary_folder);

files = dir(fullfile(results_directory,'*.mat'));
scene = strings(0,1);
controller = strings(0,1);
seed = zeros(0,1);
result_file = strings(0,1);
for index = 1:numel(files)
    full_path = fullfile(files(index).folder,files(index).name);
    loaded = load(full_path,'result');
    if ~isfield(loaded,'result')
        continue
    end
    run = loaded.result;
    if ~isfield(run,'scenario') || ~isfield(run,'controller')
        continue
    end
    scene(end+1,1) = string(run.scenario);           %#ok<AGROW>
    controller(end+1,1) = string(run.controller);    %#ok<AGROW>
    if isfield(run,'random_seed')
        seed(end+1,1) = double(run.random_seed);     %#ok<AGROW>
    else
        seed(end+1,1) = NaN;                         %#ok<AGROW>
    end
    result_file(end+1,1) = string(files(index).name); %#ok<AGROW>
end
assert(~isempty(scene), ...
    'No run_tracking_simulation results were found in %s',results_directory);

summary = table(scene,controller,seed,result_file);
writetable(summary,char(summary_path),'Encoding','UTF-8');
fprintf('indexed %d runs -> %s\n',height(summary),summary_path);
end

function absolute = fullpath_of(folder)
% dir('.') reports the folder it resolved, which normalizes '.', '..' and a
% relative path without needing the folder's contents.
entry = dir(char(folder));
absolute = entry(1).folder;
end
