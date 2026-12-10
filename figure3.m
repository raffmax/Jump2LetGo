%FIGURE3 Fig. 3 (a-c) as a MATLAB figure: convergence.
%   Draws the relative cost errors of curling and hopper and the IPOPT
%   speed-up of the event input for the hopper versus the number of
%   intervals per phase (PLOTFIG3). Nothing is recomputed here.
%
%   Data: results/results.mat if it exists (your own run of
%   studies/run_curl and studies/run_hop), otherwise the shipped reference results in
%   data/results_reference.mat.
clear;
close all;
addpath(fileparts(mfilename('fullpath')));   % this folder (setupPaths)
P = setupPaths();

file = P.resultsMat;
if ~exist(file,'file')
    file = P.dataMat;
end
fprintf('Fig. 3 from %s\n',file);
S = load(file);
miss = setdiff({'C','NsC','H','NsH'},fieldnames(S));
assert(isempty(miss),'%s lacks %s; run studies/run_curl and run_hop first.', ...
    file,strjoin(miss,', '));

plotFig3(S.C,S.H,S.NsC,S.NsH);
