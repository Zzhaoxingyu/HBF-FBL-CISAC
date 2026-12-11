function root=Setup
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'Config'),fullfile(root,'Figure'));
addpath(genpath(fullfile(root,'Algorithm')));
addpath(genpath(fullfile(root,'Third_party','manopt')));
end
