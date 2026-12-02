function status = setup(casadi_path)
%SETUP Configure MATLAB paths and verify dependencies for fwmav-robust-nmpc.
%   setup() adds the planner and simulation source folders to the MATLAB
%   path and verifies MATLAB version, toolbox availability, and CasADi.
%
%   setup(CASADI_PATH) also adds the specified CasADi MATLAB directory to
%   the path before running dependency checks.

arguments
    casadi_path (1,1) string = ""
end

repo_root = fileparts(mfilename('fullpath'));
addpath(fullfile(repo_root,'planner'));
addpath(fullfile(repo_root,'simulation'));
addpath(fullfile(repo_root,'simulation','aero'));

if strlength(casadi_path) > 0
    assert(isfolder(casadi_path), ...
        'Specified CasADi directory does not exist: %s',casadi_path);
    addpath(char(casadi_path));
end

status = struct;
status.repo_root = string(repo_root);
status.matlab_release = string(version('-release'));
status.has_optimization_toolbox = ~isempty(ver('optim')) || ...
    exist('quadprog','file') == 2;
status.has_control_toolbox = ~isempty(ver('control')) || ...
    exist('dare','file') == 2;
status.has_casadi = false;
status.casadi_version = "";

try
    status.casadi_version = string(casadi.CasadiMeta.version());
    status.has_casadi = true;
catch
    status.has_casadi = false;
end

fprintf('fwmav-robust-nmpc environment configured:\n');
fprintf('  Repository root      : %s\n',status.repo_root);
fprintf('  MATLAB release       : R%s\n',status.matlab_release);
fprintf('  Optimization Toolbox : %s\n',yesno(status.has_optimization_toolbox));
fprintf('  Control System Tbx   : %s\n',yesno(status.has_control_toolbox));
if status.has_casadi
    fprintf('  CasADi               : %s\n',status.casadi_version);
else
    fprintf('  CasADi               : not found on path (pass casadi_path to setup)\n');
end
end

function text = yesno(flag)
if flag
    text = 'available';
else
    text = 'missing';
end
end
