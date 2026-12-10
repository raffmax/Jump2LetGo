function S = fig2Style()
%FIG2STYLE Colors and line styles of Figs. 2 and 3.
%   Blue = common input, orange = event input uhat; light = piecewise-
%   constant input (PC, scheme 'zoh'), dark = piecewise-quadratic input
%   (PQ, scheme 'hs'); red circles = reconstructed event input uhat.

% colors of the four transcriptions
S.shared    = [0 0.447 0.698];    % PQ common
S.zohShared = [0.337 0.706 0.914];% PC common
S.event     = [0.835 0.369 0];    % PQ with uhat
S.zohEvent  = [0.902 0.624 0];    % PC with uhat
S.uhat      = [1 0 0];            % event input uhat (red circles)

% other colors
S.opt       = [0 0 0];            % optimum / pusher
S.object    = [0.6 0.6 0.6];      % curling object (black!40)
S.target    = [0 128 0]/255;      % curling target line
S.hog       = [0 1 0];            % curling hog line
S.aux       = [0.6 0.6 0.6];      % event lines (black!40)

% line widths and marker sizes (points)
S.lwOpt  = 1.5;                   % optimum, positions, contact force
S.lw     = 1.2;                   % transcriptions
S.lwThin = 0.5;                   % jump connectors, event lines
S.ms     = 3.5;                   % convergence markers
S.msUhat = 6;                     % event-input circles
end
