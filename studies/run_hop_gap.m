%RUN_HOP_GAP Hopper: observed vs. predicted leading error constants.
%   Shared variant: J_sh - J_ev vs. 1/2 w_N r^2/(b_n H_uu^-1 b_n') (cost gap
%   with the normal force as shared event), where r = lambda_n at the last
%   stance node of the event solution and b_n = d lambda_n/du.
%   ZOH event: J_ev - J* vs. sum_j h_j^2/24 int du*'/dt H_uu du*/dt dt.
%   H_uu = 2K for the electrical cost (HOPPARAMS), I for 1/2 u'u.
%   Uses the saved study (run_hop) and re-solves the event transcriptions,
%   warm-started as in the study (own solution on N = H.NWARM).
%   Writes results/results_hop_gap.txt.
clear;
clc;
warning('off','all');
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code/ (setupPaths)
P = setupPaths();

%% Saved study, problem and warm start
S   = load(P.resultsMat);
H   = S.H;
NsH = S.NsH;
ref = H.ref;                          % reference solution
[ocpH,~,Hm] = ocpHop(H.p);
if ~isfield(H,'warm')
    error('run_hop_gap:noWarm','results.mat has no warm-start solutions (H.warm). Run studies/run_hop first.');
end
if strcmp(H.p.cost,'electrical')
    Huu = 2*diag(H.p.Kel);            % Hessian of the running cost in u
else
    Huu = eye(2);
end
[say,fid] = openLog(fullfile(P.results,'results_hop_gap.txt'));

%% ZOH constant from the reference input: int |du/dt|^2 dt of each phase
s  = linspace(0,1,20001);
c2 = zeros(1,3);
for j = 1:3
    du    = diff(inputCurve(ref,j,s),1,2)./(diff(s)*ref.T(j));   % du/dt
    c2(j) = ref.T(j)*trapz(s(1:end-1),sum(du.*(Huu*du),1));
end

%% Observed and predicted gaps over the meshes
Ns = NsH(NsH >= 10 & NsH <= 160);
for sc = {'zoh','hs'}
    scheme = sc{1};
    Rs = H.R.(scheme).shared;         % study results with the shared node
    gw = guessFromSol(H.warm.(scheme).event);   % warm start as in the study
    for N = Ns
        k = find(NsH == N);
        e = nlpSolve(ocpH,N,scheme,'event',gw,struct('tol',studyTol()));   % as in the study

        % lift-off: last stance node of the event solution
        xN = e.X{2}(:,end);
        uN = e.uR{2};
        r  = full(Hm.lamN(xN,uN));                               % lambda_n(u-)
        % b_n = d lambda_n/du (lambda_n is affine in u)
        bn = [full(Hm.lamN(xN,[1;0]) - Hm.lamN(xN,[0;0])), ...
              full(Hm.lamN(xN,[0;1]) - Hm.lamN(xN,[0;0]))];
        du = uN - e.uh{2};                                       % jump u- -> uhat

        % quadrature weight of the last input node
        h  = e.T(2)/N;
        wN = h;                       % ZOH
        if strcmp(scheme,'hs')
            wN = h/6;                 % Hermite-Simpson
        end

        pred = 0.5*wN*r^2/(bn*(Huu\bn.'));
        obs  = Rs.J(k) - e.J;
        fac  = (du.'*Huu*du)*(bn*(Huu\bn.'))/(bn*du)^2;
        say('%3s N=%3d: gap obs %.4e pred %.4e ratio %.3f | |du|^2/proj factor %.3f | J_ev-J* %.2e\n', ...
            scheme,N,obs,pred,obs/pred,fac,e.J-ref.J);
        if strcmp(scheme,'zoh')
            pz = sum((e.T/N).^2/24.*c2);
            say('        ZOH event: J_ev-J* = %.4e, pred %.4e, ratio %.4f\n',e.J-ref.J,pz,(e.J-ref.J)/pz);
        end
    end
end
say('HS event sign of J_N - J*: %s\n',sprintf('%+.0f ',sign(H.R.hs.event.J - ref.J)));
fclose(fid);
