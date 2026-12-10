%RUN_ALL Recompute all study results from scratch.
%   Curling study, hopper study, figure data, hopper error-constant check:
%   runs run_curl, run_hop and run_hop_gap in this order (long).
addpath(fileparts(mfilename('fullpath')));   % studies/
run_curl
run_hop
run_hop_gap
