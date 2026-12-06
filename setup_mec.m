function setup_mec()
%SETUP_MEC Add the mesh-derived MEC library to the MATLAB/Octave path.
%   Run once per session from anywhere:  run('path/to/mesh-mec/setup_mec.m')
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'matlab'));
fprintf('Mesh-derived MEC library added to the path: %s\n', fullfile(root, 'matlab'));
end
