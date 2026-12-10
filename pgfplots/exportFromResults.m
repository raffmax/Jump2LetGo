function exportFromResults(P)
%EXPORTFROMRESULTS Write the figure data from the saved results.mat.
%   Needs both studies (curling: C, NsC; hopper: H, NsH) in P.resultsMat.
%   If one is missing, nothing is exported (run the missing run_* script).
%   The data are first written to a temporary folder and copied to
%   P.pgfData only if EXPORTFIGURES succeeds, so an error never leaves
%   half-deleted figure data.

%% Load the results of both studies
if ~exist(P.resultsMat,'file')
    warning('exportFromResults:missing','%s does not exist yet.',P.resultsMat);
    return
end
S = load(P.resultsMat);
need = {'C','NsC','H','NsH'};
miss = need(~isfield(S,need));
if ~isempty(miss)
    warning('exportFromResults:incomplete', ...
        'results.mat lacks %s; figure data not exported. Run run_curl / run_hop first.', ...
        strjoin(miss,', '));
    return
end

%% Export to a temporary folder
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp,'s'));
exportFigures(S.C,S.H,S.NsC,S.NsH,tmp);      % errors stop here, P.pgfData untouched

%% Copy the finished tables to the data folder
for sub = {'trajectories_data','convergence_data'}
    dst = fullfile(P.pgfData,sub{1});
    if ~exist(dst,'dir')
        mkdir(dst);
    end
    delete(fullfile(dst,'*.dat'));           % remove stale tables
    copyfile(fullfile(tmp,sub{1},'*'),dst);
end
fprintf('figure data copied to %s\n',P.pgfData);
end
