function D = fig2DataHop(H)
%FIG2DATAHOP Curves of Fig. 2 (c,d): hopper torques and contact force.
%   D = FIG2DATAHOP(H) takes the reference H (HOPREFERENCE, also part of
%   the study STUDYHOP) and re-solves the two ZOH transcriptions shown in
%   the figure (two NLPs, warm start). Curves are [t, u1, u2] (or [t, lt, ln])
%   matrices; NaN rows separate line segments. Used by PLOTFIG2HOP and
%   EXPORTFIGURES.
%
%   D.u.opt, D.u.jump, D.u.uhat     optimum, its double jump at lift-off, uhat
%   D.u.zoh                         ZOH with common input, Nzoh intervals
%   D.u.zohe, D.u.uhatZohe          ZOH with jumping input, its event input
%   D.u.hss, D.u.hssNodes           Hermite-Simpson common input, Nplot intervals
%   D.u.hse, D.u.hseNodes, D.u.uhatHse   Hermite-Simpson with jumping input
%   D.lam.opt  [t lt ln]            contact force of the optimum (0 in flight)
%   D.lam.jump [t ln]               jump of lambda_n at lift-off
%   D.lam.hss  [t lt ln]            contact force of HS common
%   D.lam.hse  [t lt ln]            contact force of HS with event input (0 in flight)
%   D.tLOhse                        lift-off time of HS with event input
%   D.tTD, D.tLO, D.tEnd            touchdown, lift-off, final time
%   D.Nplot, D.Nzoh

ref = H.ref;                    % reference solution
hsE = H.sol.hs.event;           % HS with jumping input, coarse mesh
hsS = H.sol.hs.shared;          % HS with common input, coarse mesh

tev = cumsum(ref.T);            % event times
D.tTD   = tev(1);
D.tLO   = tev(2);
D.tEnd  = tev(3);
D.Nplot = hsE.N;
D.Nzoh  = hsE.N;                % ZOH: same mesh, common input

%% (c) torques
[ocp,~,Hm] = ocpHop(H.p);
z  = nlpSolve(ocp,D.Nzoh,'zoh','shared',guessFromSol(ref));   % ZOH, common input
zE = nlpSolve(ocp,D.Nzoh,'zoh','event',guessFromSol(ref));    % ZOH, jumping input
fprintf(['hopper N=%d (ZOH %d): ok = %d %d, input errors: ZOH common %.3g, ZOH w/ jump %.3g, ' ...
    'HS common %.3g, HS w/ jump %.3g\n'],D.Nplot,D.Nzoh,z.ok,zE.ok, ...
    inputError(z,ref),inputError(zE,ref),inputError(hsS,ref),inputError(hsE,ref));

D.u.opt  = optCurve(ref);
D.u.jump = [[D.tLO; D.tLO; D.tLO], [ref.uR{2}.'; ref.uh{2}.'; ref.uL{3}.']];   % u-, uhat, u+
D.u.uhat = [D.tLO ref.uh{2}.'];
D.u.zoh  = zohCurve(z);
D.u.zohe = zohCurve(zE);
D.u.uhatZohe = [sum(zE.T(1:2)) zE.uh{2}.'];
[D.u.hss,D.u.hssNodes] = hsCurve(hsS);
[D.u.hse,D.u.hseNodes] = hsCurve(hsE);
D.u.uhatHse = [sum(hsE.T(1:2)) hsE.uh{2}.'];

%% (d) contact force: optimum and HS common
% optimum: zero in flight, stance in between (NaN columns separate the
% segments; lambda_t is not drawn in flight)
[tt,lam] = stanceForce(ref,Hm);
tt = tt + ref.T(1);
D.lam.opt = [0   D.tTD nan tt       nan D.tLO D.tEnd; ...
             nan nan   nan lam(1,:) nan nan   nan; ...
             0   0     nan lam(2,:) nan 0     0].';
D.lam.jump = [D.tLO D.tLO; lam(2,end) 0].';

% HS common: stance only
[tt,lam] = stanceForce(hsS,Hm);
tt = tt + hsS.T(1);
D.lam.hss = [tt; lam].';

% HS with event input (same mesh as Fig. 2c): zero in flight, stance in between
tE = cumsum(hsE.T);
[tt,lam] = stanceForce(hsE,Hm);
tt = tt + hsE.T(1);
D.lam.hse = [0   tE(1) nan tt       nan tE(2) tE(3); ...
             nan nan   nan lam(1,:) nan nan   nan; ...
             0   0     nan lam(2,:) nan 0     0].';
D.tLOhse = tE(2);
end

%% ------------------------------------------------------------------------
function c = optCurve(ref)
% optimal input over all phases, phases separated by NaN rows
s  = linspace(0,1,400);
t0 = 0;                         % start time of the phase
c  = [];
for j = 1:numel(ref.T)
    tj = t0 + s.'*ref.T(j);
    uj = inputCurve(ref,j,s).';
    c  = [c; tj, uj; nan(1,1+size(ref.U{j},1))]; %#ok<AGROW>
    t0 = t0 + ref.T(j);
end
c(end,:) = [];                  % no NaN row after the last phase
end

function [tt,lam] = stanceForce(sol,Hm)
% contact force in stance at the node and midpoint inputs (states interpolated)
U  = sol.U{2};
UM = sol.UM{2};
N  = size(UM,2);
tt = linspace(0,sol.T(2),2*N+1);         % nodes and midpoints

% inputs: nodes at the odd, midpoints at the even positions
uu = zeros(size(U,1),2*N+1);
uu(:,1:2:end) = U;
uu(:,2:2:end) = UM;

% states at the same times
tNodes = linspace(0,sol.T(2),size(sol.X{2},2));
xs = interp1(tNodes,sol.X{2}.',tt,'pchip').';

lam = zeros(2,numel(tt));
for k = 1:numel(tt)
    lam(:,k) = full(Hm.lamS(xs(:,k),uu(:,k)));
end
end
