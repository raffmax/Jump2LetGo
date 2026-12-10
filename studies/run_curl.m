%RUN_CURL Recompute the curling study (see STUDYCURL).
%   Writes results/results_curl.txt, stores C and NsC in
%   results/results.mat (hopper results there are kept) and re-exports the
%   pgfplots data (once the hopper results exist too).
clear;
clc;
close all;
warning('off','all');
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code/ (setupPaths)
P = setupPaths();

% run the study; the log goes to the command window and to a text file
[say,fid] = openLog(fullfile(P.results,'results_curl.txt'));
[C,NsC] = studyCurl(say);
fclose(fid);

% store the results and update the pgfplots figure data
saveResults(P.resultsMat,'C',C,'NsC',NsC);
exportFromResults(P);
