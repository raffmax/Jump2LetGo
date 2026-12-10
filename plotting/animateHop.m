function animateHop(H,opts)
%ANIMATEHOP Animation of the optimal hop in place (system sketch style).
%   ANIMATEHOP(H,opts) with the reference solution H.ref of HOPREFERENCE.
%   One leg of the E-Go on a vertical test rail: flight from apex to
%   touchdown, stance, flight back to apex, repeated opts.nHops times.
%   Drawn to scale (hip height y, thigh angle alpha, knee angle beta) with
%   the shapes and colors of the Figma system sketch: carriage between
%   two guides, thigh and shank, torsion springs at hip and knee,
%   centre-of-mass markers; no labels and arrows.
%   opts: slowdown, fps, saveAs, showTime, nHops (see PLAYANIMATION).

%% Motion: reference solution (Hermite-Simpson, N = 200 per phase)
ref = H.ref;
p   = H.p;

% time and coordinates q = [y; alpha; beta] over all phases
t0 = 0;                         % start time of the phase
tq = [];
q  = [];
for j = 1:numel(ref.T)
    tj = t0 + linspace(0,ref.T(j),size(ref.X{j},2));
    qj = ref.X{j}(1:3,:);
    if j > 1                    % q is continuous at the events:
        tj = tj(2:end);         % drop the repeated first node
        qj = qj(:,2:end);
    end
    tq = [tq tj]; %#ok<AGROW>
    q  = [q qj];  %#ok<AGROW>
    t0 = t0 + ref.T(j);
end
M.tq   = tq;
M.q    = q;
M.Tper = t0;                                      % hop period
M.l    = [p.l1 p.l2];                             % link lengths
M.c    = [p.p1/p.l1, p.p2/p.l2];                  % link CoGs along the links

%% Drawing (dimensions of the Figma drawing, 27 px = l1 = l2)
S    = figmaStyle();
px   = p.l1/27;                                   % Figma px in m
M.px = px;
M.S  = S;
xl   = [-0.30 0.30];
yl   = [-0.045 0.64];
yTop = yl(2);                                     % guides: from the top
yBot = min(q(1,:)) - 2*px;                        %   to the lowest hip
gx   = 14*px;                                     % guides at x = +-gx

% figure and axes
fig = figure('Name','Hopper','Color','w','Position',[200 80 480 560]);
ax  = axes(fig,'Position',[0.02 0.02 0.96 0.96]);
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
M.lw = lw;

% ground (depth 4 px, step 2.2 px)
x0 = -0.27;
x1 = 0.27;
n  = floor((x1 - x0 - 4*px)/(2.2*px)) + 1;        % number of strokes
[hx,hy] = hatchLines(x0 + 4*px,-0.4*px,-4*px,-3.6*px,n,2.2*px,[1 0]);
line(ax,hx,hy,'Color',S.ink,'LineWidth',lw(S.w.hatch));
line(ax,[x0 x1],[0 0],'Color',S.ink,'LineWidth',lw(S.w.ground));

% vertical guides, hatched on the outside
n = floor((yTop - yBot - 3.2*px)/(2.2*px)) + 1;
for side = [-1 1]
    [hx,hy] = hatchLines(side*gx,yTop - 3.2*px,side*3.2*px,3.2*px,n,2.2*px,[0 -1]);
    line(ax,hx,hy,'Color',S.ink,'LineWidth',lw(S.w.hatch));
    line(ax,side*gx*[1 1],[yBot yTop],'Color',S.ink,'LineWidth',lw(S.w.ground));
end

% moving parts (drawing order of the Figma file)
% leg: thigh and shank as one polyline
G.leg = line(ax,nan,nan,'Color',S.link,'LineWidth',lw(S.w.link), ...
    'LineJoin','round');

% carriage with CoM marker and hip joint, hip at its origin
G.cart = hgtransform('Parent',ax);
rectangle('Parent',G.cart,'Position',[-(gx - 0.9*px) 0 2*(gx - 0.9*px) 10*px], ...
    'Curvature',[2/(2*gx/px - 1.8) 0.2],'FaceColor',S.grey,'EdgeColor',S.ink, ...
    'LineWidth',lw(S.w.outline));
g = comMarker(ax,2.2*px,S.ink,lw(0.8*S.w.outline));
g.Parent = G.cart;
g.Matrix = makehgtform('translate',[0 5*px 0]);
dot(G.cart,1.3*px,S.ink);                         % hip joint

% torsion springs at hip and knee
G.hipSpring  = line(ax,nan,nan,'Color',S.ink,'LineWidth',lw(S.w.spring),'LineJoin','round');
G.kneeSpring = line(ax,nan,nan,'Color',S.ink,'LineWidth',lw(S.w.spring),'LineJoin','round');

% knee and foot joints
G.knee = hgtransform('Parent',ax);
dot(G.knee,1.3*px,S.ink);
G.foot = hgtransform('Parent',ax);
dot(G.foot,1.3*px,S.ink);

% CoM markers of thigh and shank
G.com1 = comMarker(ax,1.8*px,S.ink,lw(0.8*S.w.outline));
G.com2 = comMarker(ax,1.8*px,S.ink,lw(0.8*S.w.outline));

% time stamp
G.time = text(ax,xl(2) - 0.01,yl(2) - 0.01,'','HorizontalAlignment','right', ...
    'VerticalAlignment','top','Color',[0.5 0.5 0.5],'FontSize',10,'Visible',opts.showTime);

%% Play
playAnimation(fig,@(t) update(t,M,G),opts.nHops*M.Tper,opts);
end

%% ------------------------------------------------------------------------
function update(t,M,G)
% pose at time t (periodic); the knee points to -x as in the system sketch
q = interp1(M.tq,M.q.',mod(t,M.Tper),'pchip').';
y = q(1);                                         % hip height
a = q(2);                                         % thigh angle
b = q(3);                                         % knee angle

% hip, knee and foot positions
Hp = [0; y];
Kp = Hp + M.l(1)*[-sin(a); -cos(a)];
Fp = Kp + M.l(2)*[-sin(a+b); -cos(a+b)];

% leg, carriage, joints and CoM markers
set(G.leg,'XData',[Hp(1) Kp(1) Fp(1)],'YData',[Hp(2) Kp(2) Fp(2)]);
G.cart.Matrix = makehgtform('translate',[Hp; 0]);
G.knee.Matrix = makehgtform('translate',[Kp; 0]);
G.foot.Matrix = makehgtform('translate',[Fp; 0]);
G.com1.Matrix = makehgtform('translate',[Hp + M.c(1)*(Kp - Hp); 0]);
G.com2.Matrix = makehgtform('translate',[Kp + M.c(2)*(Fp - Kp); 0]);

% hip spring: from the carriage underside (left) round to the thigh
px = M.px;
Z  = zigzagArc(Hp,10.5*px,-178,-(90 + rad2deg(a) + 7),4,1.6*px,0.7);
set(G.hipSpring,'XData',Z(1,:),'YData',Z(2,:));

% knee spring: on the outer side, from the thigh round to the shank
aH = atan2d(Hp(2) - Kp(2),Hp(1) - Kp(1));         % direction knee -> hip
aF = atan2d(Fp(2) - Kp(2),Fp(1) - Kp(1));         % direction knee -> foot
aF = aH + mod(aF - aH,360);                       % counter-clockwise from aH
Z  = zigzagArc(Kp,6.5*px,aH + 8,aF - 8,4,1.3*px,0.5);
set(G.kneeSpring,'XData',Z(1,:),'YData',Z(2,:));

G.time.String = sprintf('%.2f s',t);
end

function dot(parent,r,c)
% filled joint dot of radius r at the origin of parent
rectangle('Parent',parent,'Position',[-r -r 2*r 2*r],'Curvature',[1 1], ...
    'FaceColor',c,'EdgeColor','none');
end
