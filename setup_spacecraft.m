function results_dir = setup_spacecraft()
% Add this repository's study directories to the MATLAB path.
% Returns the absolute directory used for locally generated exports.
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'studies')));
addpath(fullfile(root,'verification'));
addpath(fullfile(root,'utilities'));
addpath(fullfile(root,'models'));
results_dir = fullfile(root,'results');
if ~isfolder(results_dir)
    mkdir(results_dir);
end
end
