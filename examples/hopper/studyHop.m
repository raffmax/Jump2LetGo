function [H,NsH] = studyHop(say)
%STUDYHOP Hopper study.
%   [H,NsH] = STUDYHOP(say) prints its log with say(fmt,...) (see OPENLOG).
%
%   Steps:
%     1. reference solution (Hermite-Simpson, event input, N = NREF)
%     2. cost and input-curve accuracy of ZOH and Hermite-Simpson
%        transcriptions with shared vs. separate event nodes over the
%        meshes NsH, and IPOPT iterations (Fig. 3c); each transcription is
%        warm-started from its own solution on N = NWARM = NREF
%
%   H     reference and study results (H.R.<scheme>.<variant>,
%         H.warm.<scheme>.<variant>: the warm-start solutions, H.NWARM)
%   NsH   numbers of intervals per phase

schemes  = {'zoh','hs'};
variants = {'shared','event'};

%% 1. Reference solution (continuation from the heuristic guess)
ph = hopParams();
[ocpH,gH,Hm] = ocpHop(ph);
H    = hopReference(ph);
ref  = H.ref;
NREF = H.NREF;
xS0  = ref.X{2}(:,1);            % state at the start of stance
xT   = ref.X{2}(:,end);          % state at lift-off

say('=== hopper ===\n');
say('reference HS event N=%d: ok=%d J=%.12f T=[%.8f %.8f %.8f] iter=%d time=%.1fs\n', ...
    NREF,ref.ok,ref.J,ref.T,ref.iter,ref.time);
say('lift-off: u- = [%.5f %.5f], uhat = [%.5f %.5f], u+ = [%.5f %.5f]\n',ref.uR{2},ref.uh{2},ref.uL{3});
say('          lambda(u-) = [%.4f %.4f], lambda(uhat) = [%.1e %.1e], lambda(u+) = [%.4f %.4f]\n', ...
    full(Hm.lamS(xT,ref.uR{2})),full(Hm.lamS(xT,ref.uh{2})),full(Hm.lamS(xT,ref.uL{3})));
say('touchdown: u- = [%.5f %.5f], u+ = [%.5f %.5f], impulse = [%.4f %.4f]\n', ...
    ref.uR{1},ref.uL{2},full(Hm.impulse(ref.X{1}(:,end))));
say('apex state: y=%.4f a=%.4f beta=%.4f; stance alpha %.4f -> %.4f\n',ref.X{1}(1:3,1),xS0(2),xT(2));

% foot position at the start and end of stance (should stay at the origin)
pf0 = full(Hm.footF(xS0));
pfT = full(Hm.footF(xT));
say('foot drift in stance: start [%.1e %.1e], end [%.1e %.1e]\n',pf0,pfT);

% contact force at the stance nodes (without the last one, lift-off)
lamAll = zeros(2,size(ref.X{2},2));
for k = 1:size(lamAll,2)
    lamAll(:,k) = full(Hm.lamS(ref.X{2}(:,k),ref.U{2}(:,k)));
end
lamAll = lamAll(:,1:end-1);
say('stance: min lambda_n = %.4f, max |lambda_t|/lambda_n = %.3f\n', ...
    min(lamAll(2,:)),max(abs(lamAll(1,:))./lamAll(2,:)));

%% 2. Convergence study (warm start from the own solution on N = NWARM)
NWARM   = NREF;                                          % mesh of the warm-start solutions (= reference)
gRef    = guessFromSol(ref);                             % used only to compute them
NsH     = 5:150;                                         % warm-started from N = NWARM; failed solves are not plotted
optS    = struct('tol',studyTol());                      % IPOPT tolerance of the studies (Fig. 3)
H.tol   = optS.tol;
H.NWARM = NWARM;
say('transcription studies: IPOPT tol %.0e (as the reference), warm start from the own solution on N=%d\n', ...
    optS.tol,NWARM);
for is = 1:2
    for iv = 1:2
        scheme  = schemes{is};
        variant = variants{iv};
        isEvent = strcmp(variant,'event');

        % warm start: this transcription's own solution on N = NWARM,
        % solved once from the reference (fields used by GUESSFROMSOL)
        sw = nlpSolve(ocpH,NWARM,scheme,variant,gRef,optS);
        H.warm.(scheme).(variant) = struct('T',sw.T,'X',{sw.X},'U',{sw.U},'uh',{sw.uh}, ...
            'ok',sw.ok,'iter',sw.iter,'J',sw.J);
        gw = guessFromSol(H.warm.(scheme).(variant));
        say('%4s %6s: warm-start solution N=%d: ok=%d iter=%d err=%.2e\n', ...
            scheme,variant,NWARM,sw.ok,sw.iter,abs(sw.J-ref.J)/ref.J);

        % results over the meshes
        R = struct('err',nan(size(NsH)), ...     % relative cost error
                   'uerr',nan(size(NsH)), ...    % relative L2 input error
                   'uherr',nan(size(NsH)), ...   % relative error of the event input
                   'iter',nan(size(NsH)), ...    % IPOPT iterations
                   'time',nan(size(NsH)), ...    % IPOPT time
                   'J',nan(size(NsH)), ...       % cost
                   'ok',nan(size(NsH)));         % solved successfully
        for k = 1:numel(NsH)
            % the reference scheme is not compared with itself on fine meshes
            if strcmp(scheme,'hs') && isEvent && NsH(k) >= NREF
                continue
            end
            s = nlpSolve(ocpH,NsH(k),scheme,variant,gw,optS);
            R.err(k)  = abs(s.J - ref.J)/ref.J;
            R.uerr(k) = inputError(s,ref);
            if isEvent
                R.uherr(k) = norm(s.uh{2} - ref.uh{2})/norm(ref.uh{2});
            end
            R.iter(k) = s.iter;
            R.time(k) = s.time;
            R.J(k)    = s.J;
            R.ok(k)   = s.ok;
            % H.sol (Fig. 2) stays the solution of HOPREFERENCE
        end
        H.R.(scheme).(variant) = R;

        say('%4s %6s: err  = %s\n',scheme,variant,sprintf('%.2e ',R.err));
        say('            uerr = %s\n',sprintf('%.2e ',R.uerr));
        say('            uhat = %s\n',sprintf('%.2e ',R.uherr));
        say('            iter = %s | ok = %s\n',sprintf('%d ',R.iter),sprintf('%d',R.ok));
        say('            time = %s\n',sprintf('%.2f ',R.time));
    end
end
say('N per phase: %s\n',sprintf('%d ',NsH));
end
