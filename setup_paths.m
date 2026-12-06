function setup_paths()
%SETUP_PATHS Add the package (src) and driver scripts to the MATLAB path.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'), fullfile(root, 'scripts'));
end
