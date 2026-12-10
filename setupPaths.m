function P = setupPaths()
%SETUPPATHS Add the code to the MATLAB path; return the main folders.
%   P = SETUPPATHS() is called at the top of every script.
%
%   Folders added to the path:
%     direct/          direct multiphase transcription (nlpSolve) + helpers
%     indirect/        exact (PMP) solution of linear multiphase problems
%     examples/curl/   curling: parameters, model, OCP, study
%     examples/hopper/ hopper: parameters, model, OCP, study
%     plotting/        Fig. 2 data and drawing helpers of the animations
%     pgfplots/        export of the figure data as pgfplots tables
%     utils/           logging, saving, loading the generated dynamics
%     casadi/          CasADi (third party), if present
%   examples/*/dynamics/ is NOT added here: LOADDYNAMICS generates and adds
%   the EOM on demand (both folders contain a computeEOM.m).
%
%   Returned fields (all output stays inside this folder):
%     P.root        this folder (code/)
%     P.results     results/                  (study logs and results.mat)
%     P.resultsMat  results/results.mat       (curling C/NsC, hopper H/NsH)
%     P.pgfData     pgfplots/data/            (figure data tables)       
%     P.dataMat    data/results_reference.mat    (shipped reference study results;
%                   used by FIGURE3 if results.mat does not exist)
%   Both output folders are created on demand and are not under version
%   control.

root = fileparts(mfilename('fullpath'));
addpath(root, ...
    fullfile(root,'direct'), fullfile(root,'indirect'), ...
    fullfile(root,'examples','curl'), fullfile(root,'examples','hopper'), ...
    fullfile(root,'plotting'), fullfile(root,'pgfplots'), ...
    fullfile(root,'utils'));
if isfolder(fullfile(root,'casadi'))          % optional local CasADi copy
    addpath(fullfile(root,'casadi'));
end

P.root       = root;
P.results    = fullfile(root,'results');
P.resultsMat = fullfile(P.results,'results.mat');
P.pgfData    = fullfile(root,'pgfplots','data');
P.dataMat   = fullfile(root,'data','results_reference.mat');
end
