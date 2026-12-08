function setup_paths()
%SETUP_PATHS  Add the A-CHA model and utility folders to the path.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'models'), fullfile(root, 'utils'), fullfile(root, 'scripts'));
end
