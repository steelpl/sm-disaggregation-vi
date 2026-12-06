function setup_paths()
%SETUP_PATHS Add the package (src), driver scripts and external code to the path.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'), fullfile(root, 'scripts'), fullfile(root, 'external'));
end
