%EXPORT_PGFPLOTS Write the pgfplots data of Figs. 2 and 3 from saved results.
%   Reads results/results.mat (written by studies/run_curl and run_hop)
%   and writes pgfplots/data/trajectories_data/ (Fig. 2) and
%   pgfplots/data/convergence_data/ (Fig. 3). For drawing the figures with
%   pgfplots (copy both folders next to the figure .tex files). Re-solves a few small NLPs for Fig. 2.
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code/ (setupPaths)
P = setupPaths();
exportFromResults(P);
