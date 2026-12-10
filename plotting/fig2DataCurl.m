function D = fig2DataCurl(C)
%FIG2DATACURL Curves of Fig. 2 (a,b): curling input and positions.
%   D = FIG2DATACURL(C) takes the exact optimum C (CURLOPTIMUM, also part
%   of the study STUDYCURL) and re-solves the three coarse transcriptions shown in
%   the figure (a few small NLPs). Curves are [t, value] matrices; NaN rows
%   separate line segments. Used by PLOTFIG2CURL and EXPORTFIGURES.
%
%   D.u.opt, D.u.jump, D.u.uhat     optimum, its jump at release, uhat
%   D.u.zoh                         ZOH with common input, Nzoh intervals
%   D.u.zohe, D.u.uhatZohe          ZOH with jumping input, its event input
%   D.u.hss, D.u.hssNodes           Hermite-Simpson common input (curve, nodes)
%   D.u.hse, D.u.hseNodes, D.u.uhatHse   Hermite-Simpson with jumping input
%   D.x.object, D.x.pusher          positions over [0, tRest]
%   D.tau, D.tEnd, D.tRest, D.d, D.xh, D.Nplot, D.Nzoh   scalars
%   (release, end of the pusher motion t_2, instant the object rests at d)

D.Nplot = 5;                    % coarse mesh, for display only
D.Nzoh  = D.Nplot;              % ZOH: same mesh, common input

tr  = C.tr;                     % sampled exact trajectories
p   = C.p;
tau = C.T(1);                   % release time
D.tau  = tau;
D.tEnd = sum(C.T);
D.d    = p.d;
D.xh   = p.xh;

%% (a) input: optimum, ZOH, Hermite-Simpson common and with jump
ocp = ocpCurl(p,true);                           % forward motion, as in the study (Fig. 3)
g   = guessFromSol(C.sol.hs.event);              % warm start
z   = nlpSolve(ocp,D.Nzoh,'zoh','shared',g);     % ZOH, common input
zE  = nlpSolve(ocp,D.Nzoh,'zoh','event',g);      % ZOH, jumping input
hS  = nlpSolve(ocp,D.Nplot,'hs','shared',g);     % HS, common input
hE  = nlpSolve(ocp,D.Nplot,'hs','event',g);      % HS, jumping input
fprintf('curling N=%d (ZOH %d): ok = %d %d %d %d, cost errors ZOH %.2e %.2e, HS %.2e %.2e\n', ...
    D.Nplot,D.Nzoh,z.ok,zE.ok,hS.ok,hE.ok,abs([z.J zE.J hS.J hE.J]-C.s.J)/C.s.J);

D.u.opt  = [tr.t{1} nan tr.t{2}; tr.u{1} nan tr.u{2}].';
D.u.jump = [tau tau; tr.u{1}(end) tr.u{2}(1)].';
D.u.uhat = [tau C.s.uhat];
D.u.zoh  = zohCurve(z);
D.u.zohe = zohCurve(zE);
D.u.uhatZohe = [zE.T(1) zE.uh{1}];
[D.u.hss,D.u.hssNodes] = hsCurve(hS);
[D.u.hse,D.u.hseNodes] = hsCurve(hE);
D.u.uhatHse = [hE.T(1) hE.uh{1}];

%% (b) positions over [0, tRest]
% the pusher rests at the hog line from t_2 on, the object slides on and
% comes to rest at d
a  = p.mu*p.g;                  % friction deceleration
v  = C.th(2);                   % release speed
D.tRest = tau + v/a;            % instant the object comes to rest
tt = linspace(tau,D.tRest,300);
ts = tt - tau;                  % time since the release
so = C.s.xT{1}(1) + v*ts - 0.5*a*ts.^2;          % sliding object
D.x.object = [tr.t{1} tt; tr.x{1}(1,:) so].';
D.x.pusher = [tr.t{1} tr.t{2} D.tRest; tr.x{1}(1,:) tr.x{2}(1,:) p.xh].';
end
