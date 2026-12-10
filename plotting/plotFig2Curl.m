function fig = plotFig2Curl(D,ax)
%PLOTFIG2CURL Draw Fig. 2 (a,b): curling.
%   fig = PLOTFIG2CURL(D) with the curves D of FIG2DATACURL opens a new
%   figure; PLOTFIG2CURL(D,[axA axB]) draws into two given axes (FIGURE2).
%   (a) input u with N = 5: PC (light) and PQ (dark), each with common
%       input (blue) and with event input (orange); PQ with event input
%       coincides with the analytical optimum. Red: event input uhat = 0.
%   (b) optimal positions of pusher and object, both at rest at t_2.

S = fig2Style();
if nargin < 2
    fig = figure('Name','Fig. 2 (a,b): curling','Color','w','Position',[100 100 760 300]);
    tl  = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
    ax  = [nexttile(tl) nexttile(tl)];
else
    fig = ancestor(ax(1),'figure');
end
tau  = D.tau;                  % release t_1
tEnd = D.tEnd;                 % final time t_2

%% (a) input
a = ax(1);
hold(a,'on');
box(a,'on');
xline(a,[tau tEnd],':','Color',S.aux,'LineWidth',0.8,'HandleVisibility','off');
h(1) = pcStairs(a,D.u.zoh,S.zohShared,S.lw);                     % PC common
h(3) = pcStairs(a,D.u.zohe,S.zohEvent,S.lw);                     % PC with uhat
h(2) = plot(a,D.u.hss(:,1),D.u.hss(:,2),'Color',S.shared,'LineWidth',S.lw);   % PQ common
h(4) = plot(a,D.u.hse(:,1),D.u.hse(:,2),'Color',S.event,'LineWidth',S.lw);    % PQ with uhat
plot(a,D.u.uhat(1),D.u.uhat(2),'o','Color',S.uhat,'MarkerSize',S.msUhat, ...
    'LineWidth',1,'HandleVisibility','off');
text(a,tau+0.1,0.1,'$\hat u=0$','Interpreter','latex','Color',S.uhat, ...
    'VerticalAlignment','bottom');
boxText(a,0.2,-0.95,'$\lambda=\tilde m u$');
boxText(a,4,-0.95,'$\lambda=0$');

xlim(a,[0 tEnd]);
ylim(a,[-1.2 3.5]);
xticks(a,[0 tau 6 tEnd]);
xticklabels(a,{'0',sprintf('t_1=%g',tau),'6',sprintf('t_2=%g',tEnd)});
xlabel(a,'t [s]');
title(a,'(a) curling: input u [N]','FontWeight','normal');
legend(a,h,{'PC common','PQ common','PC with $\hat u$','PQ with $\hat u$ (analytical)'}, ...
    'Interpreter','latex','Location','northeast','FontSize',8);

%% (b) positions
b = ax(2);
hold(b,'on');
box(b,'on');
xline(b,[tau tEnd],':','Color',S.aux,'LineWidth',0.8);
yline(b,D.d,'--','Color',S.target);
yline(b,D.xh,'--','Color',S.hog);
plot(b,D.x.object(:,1),D.x.object(:,2),'Color',S.object,'LineWidth',S.lwOpt);
plot(b,D.x.pusher(:,1),D.x.pusher(:,2),'Color',S.opt,'LineWidth',S.lwOpt);

% release point and labels
[~,iRel] = min(abs(D.x.pusher(:,1) - tau));     % pusher (= object) at the release
qRel = D.x.pusher(iRel,2);
plot(b,tau,qRel,'o','Color',S.uhat,'MarkerSize',S.msUhat,'LineWidth',1);
text(b,tau,qRel,'  detachment','FontSize',8,'VerticalAlignment','top');
text(b,6.6,2.34,'object $q_\mathrm{o}$','Interpreter','latex','Color',S.object, ...
    'HorizontalAlignment','right');
text(b,0.98*tEnd,1.79,'pusher $q_\mathrm{p}$','Interpreter','latex', ...
    'HorizontalAlignment','right','VerticalAlignment','top');
text(b,0.27,D.xh,'hog line','Color',S.hog,'FontSize',7,'VerticalAlignment','bottom');
text(b,0.27,D.d,'target','Color',S.target,'FontSize',7,'VerticalAlignment','bottom');

xlim(b,[0 tEnd]);
ylim(b,[0 2.8]);
xticks(b,[0 tau 6 tEnd]);
xticklabels(b,{'0',sprintf('t_1=%g',tau),'6',sprintf('t_2=%g',tEnd)});
xlabel(b,'t [s]');
title(b,'(b) curling: positions [m]','FontWeight','normal');
end

%% ------------------------------------------------------------------------
function boxText(ax,x,y,str)
% small boxed label (phase annotation)
text(ax,x,y,str,'Interpreter','latex','FontSize',8,'EdgeColor','k', ...
    'BackgroundColor','w','Margin',1.5,'VerticalAlignment','bottom');
end
