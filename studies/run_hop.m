%RUN_HOP Recompute the hopper study (see STUDYHOP).
%   Writes results/results_hop.txt, stores H and NsH in
%   results/results.mat (curling results there are kept) and re-exports the
%   pgfplots data (once the curling results exist too). Takes long
%   (reference with N = 200, many NLPs).
clear;
clc;
close all;
warning('off','all');
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code/ (setupPaths)
P = setupPaths();

% run the study; the log goes to the command window and to a text file
[say,fid] = openLog(fullfile(P.results,'results_hop.txt'));
[H,NsH] = studyHop(say);
fclose(fid);

% store the results and update the pgfplots figure data
saveResults(P.resultsMat,'H',H,'NsH',NsH);
exportFromResults(P);
