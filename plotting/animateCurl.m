function animateCurl(C,opts)
%ANIMATECURL Animation of the optimal curling solution (system sketch style).
%   ANIMATECURL(C,opts) with the exact solution C of CURLOPTIMUM. The
%   pusher pushes the object, releases it at tau (input jump to uhat = 0)
%   and stops at the hog line at t_2; the object slides on and comes to
%   rest at the target. Drawn to scale (positions in m) with the body
%   shapes and colors of the Figma system sketch, without labels and
%   arrows. opts: slowdown, fps, saveAs, showTime (see PLAYANIMATION).

%% Motion (exact optimum; after t_2 the pusher rests at the hog line)
p = C.p;
M.tr   = C.tr;                  % sampled exact trajectories
M.tau  = C.T(1);                % release time
M.t2   = sum(C.T);              % end of the pusher motion
M.xh   = p.xh;                  % hog line
M.a    = p.mu*p.g;              % friction deceleration
M.v    = C.th(2);               % release speed
M.sRel = C.s.xT{1}(1);          % release position
tEnd   = M.tau + M.v/M.a + 0.4; % until the object rests at d (+ 0.4 s)

%% Drawing (body dimensions of the Figma drawing, 62 px = 1 m)
S  = figmaStyle();
px = 1/62;                      % Figma px in m
wp = 18*px;                     % pusher: width
hp = 12*px;                     %         height
wo = 16*px;                     % object: width
ho =  9*px;                     %         height
ro =  2*px;                     %         corner radius
xl = [-0.42 p.d + 0.30];        % from behind the start to past the target
yl = [-0.10 0.36];

% figure and axes: 580 px per m, limited to the screen
wFig = min(1500,round(580*diff(xl)));
fig  = figure('Name','Curling','Color','w','Position',[100 200 wFig 300]);
ax   = axes(fig,'Position',[0.02 0.04 0.96 0.92]);
hold(ax,'on');
axis(ax,'equal');
axis(ax,'off');
xlim(ax,xl);
ylim(ax,yl);

% line widths: Figma px -> pt at the scale of the axes
ax.Units = 'points';
pos = ax.Position;
ax.Units = 'normalized';
lw = @(w) w*px*min(pos(3)/diff(xl),pos(4)/diff(yl));

% ground: line and hatching (as build_fig1.py: depth 4 px, step 2.2 px)
x0 = xl(1) + 0.02;
x1 = xl(2) - 0.02;
n  = floor((x1 - x0 - 4*px)/(2.2*px)) + 1;     % number of strokes
[hx,hy] = hatchLines(x0 + 4*px,-0.4*px,-4*px,-3.6*px,n,2.2*px,[1 0]);
line(ax,hx,hy,'Color',S.ink,'LineWidth',lw(S.w.hatch));
line(ax,[x0 x1],[0 0],'Color',S.ink,'LineWidth',lw(S.w.ground));

% hog line and target with flag
line(ax,[p.xh p.xh],[0 15*px],'Color',S.ink,'LineWidth',lw(S.w.hog));
line(ax,[p.d p.d],[0 18*px],'Color',S.ink,'LineWidth',lw(S.w.target),'LineStyle','--');
patch(ax,p.d + [0 6 0]*px,[18 15.5 13]*px,S.ink,'EdgeColor',S.ink,'LineWidth',lw(0.3));

% bodies (contact face at x = 0 in their own frames)
gP = hgtransform('Parent',ax);                  % pusher
rectangle('Parent',gP,'Position',[-wp 0 wp hp],'FaceColor',S.grey, ...
    'EdgeColor',S.ink,'LineWidth',lw(S.w.outline));
gO = hgtransform('Parent',ax);                  % object
rectangle('Parent',gO,'Position',[0 0 wo ho],'Curvature',[2*ro/wo 2*ro/ho], ...
    'FaceColor',S.light,'EdgeColor',S.ink,'LineWidth',lw(S.w.outline));

% time stamp
hT = text(ax,xl(2) - 0.03,yl(2) - 0.02,'','HorizontalAlignment','right', ...
    'VerticalAlignment','top','Color',[0.5 0.5 0.5],'FontSize',10,'Visible',opts.showTime);

%% Play
playAnimation(fig,@(t) update(t,M,gP,gO,hT),tEnd,opts);
end

%% ------------------------------------------------------------------------
function update(t,M,gP,gO,hT)
% move both bodies to their positions at time t
[xp,xo] = positions(t,M);
gP.Matrix = makehgtform('translate',[xp 0 0]);
gO.Matrix = makehgtform('translate',[xo 0 0]);
hT.String = sprintf('%.2f s',t);
end

function [xp,xo] = positions(t,M)
% contact-face positions of pusher and object at time t

% pushing together
if t <= M.tau
    xp = interp1(M.tr.t{1},M.tr.x{1}(1,:),t);
    xo = xp;
    return
end

% pusher: brakes until t_2, then rests at the hog line
if t <= M.t2
    xp = interp1(M.tr.t{2},M.tr.x{2}(1,:),t);
else
    xp = M.xh;
end

% object: slides and stops at d
ts = min(t - M.tau, M.v/M.a);       % sliding time
xo = M.sRel + M.v*ts - 0.5*M.a*ts^2;
end
