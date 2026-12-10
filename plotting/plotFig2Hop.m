function fig = plotFig2Hop(D,ax)
%PLOTFIG2HOP Draw Fig. 2 (c,d): hopper.
%   fig = PLOTFIG2HOP(D) with the curves D of FIG2DATAHOP opens a new
%   figure; PLOTFIG2HOP(D,[axC axD]) draws into two given axes (FIGURE2).
%   (c) joint torques with N = 10 per phase; for clarity the hip torque
%       u_alpha with PC and the knee torque u_beta with PQ inputs, each with
%       common input (blue) and with event input (orange). Red: the
%       reconstructed event input uhat (PQ).
%   (d) normal contact force (PQ): with the event input it drops
%       discontinuously to zero at lift-off, the common input forces it to
%       zero at the last stance node.

S = fig2Style();
if nargin < 2
    fig = figure('Name','Fig. 2 (c,d): hopper','Color','w','Position',[100 100 1000 300]);
    axC = axes(fig,'Position',[0.06 0.15 0.62 0.74]);
    axD = axes(fig,'Position',[0.76 0.15 0.22 0.74]);
    ax  = [axC axD];
else
    fig = ancestor(ax(1),'figure');
end
tEnd = D.tEnd;
yl   = [-16 16];               % fixed torque range

%% (c) torques
c = ax(1);
hold(c,'on');
box(c,'on');
xline(c,[D.tTD D.tLO],':','Color',S.aux,'LineWidth',0.8,'HandleVisibility','off');
h(1) = pcStairs(c,D.u.zoh(:,[1 2]),S.zohShared,S.lw);                      % u_alpha, PC common
h(2) = plot(c,D.u.hss(:,1),D.u.hss(:,3),'Color',S.shared,'LineWidth',S.lw); % u_beta,  PQ common
h(3) = pcStairs(c,D.u.zohe(:,[1 2]),S.zohEvent,S.lw);                      % u_alpha, PC with uhat
h(4) = plot(c,D.u.hse(:,1),D.u.hse(:,3),'Color',S.event,'LineWidth',S.lw);  % u_beta,  PQ with uhat
plot(c,D.u.uhatHse(1)*[1 1],D.u.uhatHse(2:3),'o','Color',S.uhat, ...
    'MarkerSize',S.msUhat,'LineWidth',1,'HandleVisibility','off');
text(c,D.u.uhatHse(1)-0.02,D.u.uhatHse(3)+0.8,'$\hat u_\beta$','Interpreter','latex', ...
    'Color',S.uhat,'HorizontalAlignment','center');
text(c,D.u.uhatHse(1)-0.02,D.u.uhatHse(2)-1.1,'$\hat u_\alpha$','Interpreter','latex', ...
    'Color',S.uhat,'HorizontalAlignment','center');

% phase and event labels
tPh = [D.tTD/2, (D.tTD+D.tLO)/2, (D.tLO+tEnd)/2];
lbl = {'flight','stance','flight'};
for k = 1:3
    text(c,tPh(k),yl(1)+1.8,lbl{k},'FontSize',8,'EdgeColor','k','BackgroundColor','w', ...
        'Margin',1.5,'HorizontalAlignment','center');
end
text(c,D.tTD,2,' touchdown','FontSize',7,'VerticalAlignment','bottom');
text(c,D.tLO,2,' liftoff','FontSize',7,'VerticalAlignment','bottom');

xlim(c,[0 tEnd]);
ylim(c,yl);
xlabel(c,'t [s]');
title(c,'(c) hopper: input torques u [Nm]','FontWeight','normal');
legend(c,h,{'$u_\alpha$ (PC common)','$u_\beta$ (PQ common)', ...
    '$u_\alpha$ (PC with $\hat u$)','$u_\beta$ (PQ with $\hat u$)'}, ...
    'Interpreter','latex','NumColumns',2,'Location','northwest','FontSize',8);

%% (d) normal contact force
d = ax(2);
hold(d,'on');
box(d,'on');
plot(d,D.lam.hss(:,1),D.lam.hss(:,3),'Color',S.shared,'LineWidth',S.lwOpt);
plot(d,D.lam.hse(:,1),D.lam.hse(:,3),'Color',S.event,'LineWidth',S.lwOpt);
plot(d,D.tLOhse,0,'o','Color',S.uhat,'MarkerSize',S.msUhat,'LineWidth',1,'HandleVisibility','off');
xlim(d,[0 tEnd]);
ylim(d,[-4.8 200]);
yticks(d,0:50:150);
xlabel(d,'t [s]');
title(d,'(d) hopper: force [N]','FontWeight','normal');
legend(d,{'$\lambda_\mathrm{N}$ (PQ common)','$\lambda_\mathrm{N}$ (PQ with $\hat u$)'}, ...
    'Interpreter','latex','Location','northeast','FontSize',8);
end
