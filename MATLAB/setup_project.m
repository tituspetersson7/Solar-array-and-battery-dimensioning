function root = setup_project()
%SETUP_PROJECT  Put every project folder on the MATLAB path; return the project root.
%   root = setup_project
%
%   Every script starts with
%       addpath(fileparts(fileparts(mfilename('fullpath'))));  setup_project;
%   so nothing depends on the current folder. Safe to call repeatedly.
%   Consumer/ramp_python (the offline Python pipeline and its virtual
%   environment) is deliberately left off the path.
root = fileparts(mfilename('fullpath'));
addpath(root, ...
        fullfile(root, 'Common'), ...
        fullfile(root, 'Generator'), genpath(fullfile(root, 'Generator', 'lib')), ...
        fullfile(root, 'Consumer'), fullfile(root, 'Consumer', 'lib'), fullfile(root, 'Consumer', 'data'), ...
        fullfile(root, 'System'), fullfile(root, 'System', 'lib'));
end
