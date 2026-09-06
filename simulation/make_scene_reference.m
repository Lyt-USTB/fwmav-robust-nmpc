function reference = make_scene_reference(scenario,cfg,root)
%MAKE_SCENE_REFERENCE Build one scene reference with a prediction tail.
% The samples on [0,T] come from the stored references.  Only the
% prediction tail Np*Ts is appended, and it never enters the tracking
% metrics.
arguments
    scenario (1,1) string {mustBeMember(scenario,["figure8","spiral","sphere","wall"])}
    cfg struct
    root (1,1) string = string(fileparts(mfilename('fullpath')))
end

% Tracking reads the final trajectory files directly.
final_csv = fullfile(root,'..','planner','results', ...
    char(scenario)+"_trajectory_final.csv");
assert(isfile(final_csv), ...
    'The final reference file is missing: %s',final_csv);
reference = make_reference(scenario,cfg,root);
end
