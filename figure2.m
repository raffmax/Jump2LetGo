%FIGURE2 Fig. 2 (a-d): optimal inputs at detachment, one MATLAB figure.
%   Computes the curling optimum (CURLOPTIMUM, seconds) and the hopper
%   reference (HOPREFERENCE, a few minutes), re-solves the coarse
%   transcriptions drawn in the figure (curling N = 5, hopper N = 10 per
%   phase) and draws all four panels side by side.
%   For one example only (with animation) run CURLING or HOPPER instead.
clear;
close all;
addpath(fileparts(mfilename('fullpath')));   % this folder (setupPaths)
setupPaths();

%% Curves of both examples
Dc = fig2DataCurl(curlOptimum(curlParams()));
Dh = fig2DataHop(hopReference(hopParams()));

%% Layout: relative panel widths
fig = figure('Name','Fig. 2: optimal inputs at detachment','Color','w', ...
    'Position',[50 200 1500 330]);
w   = [0.16 0.16 0.372 0.113];
gap = 0.052;
s   = 0.93/(sum(w) + 3*gap);           % scale to the figure width
x   = 0.045;
ax  = gobjects(1,4);
for k = 1:4
    ax(k) = axes(fig,'Position',[x 0.17 s*w(k) 0.70]);
    x = x + s*(w(k) + gap);
end
plotFig2Curl(Dc,ax(1:2));
plotFig2Hop(Dh,ax(3:4));
