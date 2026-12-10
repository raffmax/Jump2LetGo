%HOPPER Hopper example: optimal hop in place, Fig. 2 (c,d) and animation.
%   One leg of the E-Go quadruped on a vertical test rail hops from apex to
%   apex (flight, stance, flight); lift-off is an input-dependent event
%   (contact force lambda(uhat) = 0). The script
%     1. computes the reference solution (Hermite-Simpson with event input,
%        N = 200 per phase, HOPREFERENCE)                  a few minutes
%     2. solves the coarse direct transcriptions of Fig. 2 and draws
%        Fig. 2 (c,d)                                      up to 2 min
%     3. plays the animation (system sketch style)
%   Nothing is loaded from disk; everything is computed here.
clear;
close all;
addpath(fileparts(mfilename('fullpath')));   % code/ (setupPaths)
setupPaths();

%% Settings of the animation
anim.slowdown = 5;       % playback: 5 times slower than real time
anim.fps      = 200;     % frames per second of model time
anim.saveAs   = '';      % e.g. 'hopper.gif' or 'hopper.mp4' to record
anim.showTime = true;    % time stamp in the corner
anim.nHops    = 3;       % number of hops shown (the motion is periodic)

%% 1. Reference solution
p = hopParams();
H = hopReference(p);
fprintf('hopper: J* = %.6f, T = [%.4f %.4f %.4f] s\n',H.ref.J,H.ref.T);

%% 2. Fig. 2 (c,d)
D = fig2DataHop(H);
plotFig2Hop(D);

%% 3. Animation
animateHop(H,anim);
