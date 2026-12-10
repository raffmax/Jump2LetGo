function fig = plotFig3(C,H,NsC,NsH)
%PLOTFIG3 Draw Fig. 3: convergence of the transcriptions.
%   fig = PLOTFIG3(C,H,NsC,NsH) with the study results of STUDYCURL (C, NsC)
%   and STUDYHOP (H, NsH), as stored in results/results.mat.
%   (a) curling: relative cost error |J^N - J*|/J* versus N per phase
%   (b) hopper:  relative cost error
%   (c) hopper:  speed-up of the event input, i.e. the ratio of IPOPT
%       iterations n_common / n_with uhat (above 1: event input is faster)
%   Blue: common input, orange: event input; light/squares: piecewise-
%   constant input (PC, scheme 'zoh'), dark/circles: piecewise-quadratic
%   input (PQ, scheme 'hs'). Triangles mark the convergence orders. Meshes 5 <= N <= 125 are shown, errors below 1e-13 (exact
%   up to round-off) are drawn at 1e-15, and failed solves are omitted.
S    = fig2Style();
Nlim = [5 125];                   % plotted meshes per phase

fig = figure('Name','Fig. 3: convergence','Color','w','Position',[100 100 640 560]);
axA = axes(fig,'Position',[0.11 0.56 0.36 0.33]);
axB = axes(fig,'Position',[0.60 0.56 0.36 0.33]);
axC = axes(fig,'Position',[0.11 0.09 0.85 0.31]);

%% (a) curling: cost
h = convPlots(axA,C.R,NsC,Nlim,S);
slope(axA,S.shared,10,5,100,1,'above');
slope(axA,S.zohEvent,12,3e-6,120,2,'below');
text(axA,25,5e-15,'exact (analytical)','Color',S.event,'FontSize',8, ...
    'HorizontalAlignment','center','VerticalAlignment','bottom');
styleAxes(axA,'(a) curling: cost',[1e-16 10]);
ylabel(axA,'$|J^N-J^\ast|/J^\ast$','Interpreter','latex');

%% (b) hopper: cost
convPlots(axB,H.R,NsH,Nlim,S);
slope(axB,S.shared,10,0.9,100,1,'above');
slope(axB,S.zohEvent,40,1.2e-4,120,2,'below');
slope(axB,S.event,12,1e-6,120,4,'below');
styleAxes(axB,'(b) hopper: cost',[1e-11 1]);

lg = legend(axA,h,{'PC common','PQ common','PC with $\hat u$','PQ with $\hat u$'}, ...
    'Interpreter','latex','Orientation','horizontal','FontSize',8,'Box','off');
lg.Position(1:2) = [0.5-lg.Position(3)/2, 0.94];

%% (c) hopper: speed-up of the event input (ratio of IPOPT iterations)
hold(axC,'on');
keep = NsH(:) >= Nlim(1) & NsH(:) <= Nlim(2);
N    = NsH(keep);
spec = {'zoh','s',0.6*S.event + 0.4*[1 1 1]; 'hs','o',S.event};   % PC: cJump!60
for k = 1:2
    Rs = H.R.(spec{k,1}).shared;
    Re = H.R.(spec{k,1}).event;
    r  = Rs.iter(keep)./Re.iter(keep);
    r(Rs.ok(keep) ~= 1 | Re.ok(keep) ~= 1) = NaN;
    plot(axC,N,r,['-' spec{k,2}],'Color',spec{k,3},'LineWidth',0.8, ...
        'MarkerSize',S.ms,'MarkerFaceColor','w');
end
yline(axC,1,'--','Color',S.aux,'HandleVisibility','off');
set(axC,'XScale','log','YScale','log','Box','on','FontSize',9);
xlim(axC,[4 140]); xticks(axC,[5 10 20 50 100]);
ylim(axC,[0.5 150]); yticks(axC,[1 2 10 100]);
xlabel(axC,'$N$ per phase','Interpreter','latex');
ylabel(axC,'$n_\mathrm{common}/n_{\mathrm{with}\,\hat u}$','Interpreter','latex');
legend(axC,{'PC','PQ'},'Location','northwest','FontSize',8);
title(axC,'(c) hopper: convergence speed-up with event input','FontWeight','normal');
end

%% ------------------------------------------------------------------------
function h = convPlots(ax,R,Ns,Nlim,S)
% the four error curves of one panel, in the order of the legend
hold(ax,'on');
keep = Ns(:) >= Nlim(1) & Ns(:) <= Nlim(2);
N    = Ns(keep);
spec = {'zoh','shared','s',S.zohShared; 'hs','shared','o',S.shared; ...
        'zoh','event','s',S.zohEvent;   'hs','event','o',S.event};
h = gobjects(1,4);
for k = 1:4
    Rk  = R.(spec{k,1}).(spec{k,2});
    err = Rk.err(keep);
    err(err < 1e-13) = 1e-15;       % exact up to round-off
    err(Rk.ok(keep) ~= 1) = NaN;    % failed solves are not drawn
    h(k) = plot(ax,N,err,['-' spec{k,3}],'Color',spec{k,4},'LineWidth',0.8, ...
        'MarkerSize',S.ms,'MarkerFaceColor','w');
end
end

function slope(ax,col,x0,y0,x1,p,where)
% triangle with hypotenuse from (x0,y0) to (x1,y0 (x0/x1)^p), labeled p
y1 = y0*(x0/x1)^p;
if strcmp(where,'below')
    xs = [x0 x1 x0 x0]; ys = [y0 y1 y1 y0]; xl = x0; ha = 'right';
else
    xs = [x0 x1 x1 x0]; ys = [y0 y1 y0 y0]; xl = x1; ha = 'left';
end
plot(ax,xs,ys,'-','Color',col,'LineWidth',0.5,'HandleVisibility','off');
text(ax,xl,sqrt(y0*y1),sprintf(' %g ',p),'Color',col,'FontSize',8,'HorizontalAlignment',ha);
end

function styleAxes(ax,ttl,yl)
set(ax,'XScale','log','YScale','log','Box','on','FontSize',9);
xlim(ax,[4 140]);
xticks(ax,[5 10 20 50 100]);
ylim(ax,yl);
yticks(ax,[1e-15 1e-10 1e-5 1]);
xlabel(ax,'$N$ per phase','Interpreter','latex');
title(ax,ttl,'FontWeight','normal');
end
