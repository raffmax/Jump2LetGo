%CURLING Curling example: optimal solution, Fig. 2 (a,b) and animation.
%   A pusher pushes an object and releases it (input-dependent event:
%   contact force lambda(uhat) = 0); both come to rest at the final time,
%   the pusher at the hog line and the object at the target. The script
%     1. computes the exact optimum (indirect, CURLOPTIMUM)        ~10 s
%     2. solves the coarse direct transcriptions of Fig. 2 and draws
%        Fig. 2 (a,b)                                             ~10 s
%     3. plays the animation (system sketch style)
%   Nothing is loaded from disk; everything is computed here.
clear;
close all;
addpath(fileparts(mfilename('fullpath')));   % code/ (setupPaths)
setupPaths();

%% Settings of the animation
anim.slowdown = 1;       % playback: 1 = real time
anim.fps      = 60;      % frames per second of model time
anim.saveAs   = '';      % e.g. 'curling.gif' or 'curling.mp4' to record
anim.showTime = true;    % time stamp in the corner

%% 1. Optimal solution
p = curlParams();
C = curlOptimum(p);
fprintf('curling: T1 = %.4f s, v = %.4f m/s, T2 = %.4f s, J* = %.6f\n',C.th,C.s.J);

%% 2. Fig. 2 (a,b)
D = fig2DataCurl(C);
plotFig2Curl(D);

%% 3. Animation
animateCurl(C,anim);
