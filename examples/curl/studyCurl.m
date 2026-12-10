function [C,NsC] = studyCurl(say)
%STUDYCURL Exact (indirect) solution and direct transcriptions of curling.
%   [C,NsC] = STUDYCURL(say) prints its log with say(fmt,...) (see OPENLOG).
%
%   Release time t1 and final time t2 are fixed, and both bodies come to
%   rest at t2. The object's free slide then fixes the release state, and
%   the exact solution is in closed form (see CURLOPTIMUM).
%   Coulomb friction opposes the velocity. No inequality constraints are
%   imposed: at the optimum all velocities are non-negative, the pusher
%   stays behind the object and stops at the hog line without crossing it
%   (checked below), so the friction is constant along the optimal
%   trajectory. Strategies in which the pusher overshoots the line and
%   returns (friction reversed) are optimized separately and are more
%   expensive.
%
%   Steps:
%     1. exact optimum (event input uhat)
%     2. checks of the exact optimum (log only)
%     3. convergence of the four transcriptions over the meshes NsC
%     4. cost gap of the shared node vs. its prediction
%
%   C     exact solutions and study results (C.R.<scheme>.<variant>)
%   NsC   numbers of intervals per phase

schemes  = {'zoh','hs'};
variants = {'shared','event'};

%% Parameters
pc   = curlParams();
Mc   = pc.mp + pc.mo;           % mass moved in contact
a    = pc.mu*pc.g;              % friction deceleration
Fbrk = pc.mu*Mc*pc.g;           % breakaway force

%% 1. Exact optimum (closed form)
C  = curlOptimum(pc);
th = C.th;                      % [T1, v, T2]
sc = C.s;                       % exact solution
tr = C.tr;                      % its sampled trajectories
pr = modelCurl(pc);

%% 2. Checks of the exact optimum
% gap between object and pusher after the release (must stay >= 0)
to     = tr.t{2} - pc.t1;                             % time since the release
xo     = sc.xT{1}(1) + th(2)*to - 0.5*a*to.^2;        % sliding object
gapMin = min(xo(2:end) - tr.x{2}(1,2:end));

say('=== curling ===\nt1 = %.4f, t2 = %.4f (fixed), release speed v = mu g (t2 - t1) = %.10f, J* = %.12f\n', ...
    pc.t1,pc.t2,th(2),sc.J);
say('closed-form J (two block moves) - exact J* = %.1e\n',C.Jcf - sc.J);
say('release at s = %.6f (hog line %.3f): u- = %.6f, uhat = %.6f, u+ = %.6f, lambda(u-) = %.4f\n', ...
    sc.xT{1}(1),pc.xh,sc.uMinus(1),sc.uhat,sc.uPlus(2),pr.lambda(sc.xT{1},sc.uMinus(1)));
say('start: u(0+) = %.4f > breakaway force %.4f; end: u(T2-) = %.2e\n',sc.uPlus(1),Fbrk,sc.uMinus(2));
say('velocities: min contact %.3e, min braking (before rest) %.3e; pusher max position %.6f\n', ...
    min(tr.x{1}(2,2:end)),min(tr.x{2}(2,1:end-1)),max(tr.x{2}(1,:)));
say('min gap object - pusher after release %.4f m; object rests at d at t = %.4f s\n',gapMin,pc.t1 + th(2)/a);

% global check (closed form, same times and release state): the pusher
% overshoots the line by E >= 0, stops, and returns (friction reversed)
[JR,ER] = curlGlobalCheck(pc,th);
C.JR = JR;
say('global check: forward J = %.8f (closed form), best overshoot-and-return: E = %.2e, J = %.8f\n', ...
    curlForwardCost(pc,th),ER,JR);

%% 3. Convergence of the direct transcriptions
[ocpC,gC] = ocpCurl(pc,true);                 % forward motion: smooth NLP (see OCPCURL)
NsC  = 5:200;    % failed solves are not plotted
optS = struct('tol',studyTol());              % IPOPT tolerance of the studies (Fig. 3)
say('transcription studies: IPOPT tol %.0e\n',optS.tol);
for is = 1:2
    for iv = 1:2
        scheme  = schemes{is};
        variant = variants{iv};

        % results over the meshes
        R = struct('err',nan(size(NsC)), ...    % relative cost error
                   'iter',nan(size(NsC)), ...   % IPOPT iterations
                   'time',nan(size(NsC)), ...   % IPOPT time
                   'J',nan(size(NsC)), ...      % cost
                   'ok',nan(size(NsC)));        % solved successfully
        for k = 1:numel(NsC)
            s = nlpSolve(ocpC,NsC(k),scheme,variant,gC,optS);
            R.err(k)  = abs(s.J - sc.J)/sc.J;
            R.iter(k) = s.iter;
            R.time(k) = s.time;
            R.J(k)    = s.J;
            R.ok(k)   = s.ok;
            % C.sol (Fig. 2 warm start) stays the solution of CURLOPTIMUM
        end
        C.R.(scheme).(variant) = R;

        say('%4s %6s: err = %s\n',scheme,variant,sprintf('%.2e ',R.err));
        say('            iter = %s | ok = %s\n',sprintf('%d ',R.iter),sprintf('%d',R.ok));
    end
end

%% 4. Shared-node gap vs. prediction 1/2 w_N du^2
% (the durations are fixed anyway)
N  = 80;
du = sc.uMinus(1) - sc.uhat;        % jump from the left limit to uhat
for is = 1:2
    scheme  = schemes{is};
    sShared = nlpSolve(ocpC,N,scheme,'shared',gC,optS);
    sEvent  = nlpSolve(ocpC,N,scheme,'event',gC,optS);

    % quadrature weight of the last input node of the contact phase
    w = pr.T(1)/N;                  % ZOH: h
    if strcmp(scheme,'hs')
        w = w/6;                    % Hermite-Simpson: h/6
    end

    C.gap.(scheme) = [sShared.J - sEvent.J, 0.5*w*du^2];
    say('%4s gap at N=80, fixed durations: observed %.4e, predicted %.4e\n', ...
        scheme,sShared.J - sEvent.J,0.5*w*du^2);
end
end

%% ------------------------------------------------------------------------
function J = phaseCost(m,a,D,v0,v1,T)
% minimum of 1/2 int u^2 for m x'' = u - m a (a constant) moving the
% distance D in time T from speed v0 to v1 (double integrator in
% y = x + a t^2/2)
J = m^2*(6*(D - (v0 + v1)*T/2).^2./T.^3 + (v1 + a*T - v0).^2./(2*T));
end

function J = curlForwardCost(p,th,xe)
% cost of the forward strategy for th = [T1, v, T2]: push from rest to the
% release, then brake the pusher to rest at xe (default: the hog line)
if nargin < 3
    xe = p.xh;
end
Mc = p.mp + p.mo;
a  = p.mu*p.g;
sT = p.d - th(2)^2/(2*a);       % release position
J  = phaseCost(Mc,a,sT,0,th(2),th(1)) ...
   + phaseCost(p.mp,a,xe - sT,th(2),0,th(3));
end

function [JR,ER] = curlGlobalCheck(p,th)
% best overshoot-and-return strategy (closed form) and its overshoot E,
% with the release fixed as in the optimum (th = [T1, v, T2])
o  = optimset('TolX',1e-12,'TolFun',1e-14,'MaxFunEvals',2e4,'MaxIter',2e4,'Display','off');
f  = @(z) overshootCost(p,th,z);
JR = inf;
for z1 = [-1 0 1 2]
    for E = [0.05 0.3]*sqrt(p.d)
        z = fminsearch(f,[z1 E],o);
        z = fminsearch(f,z,o);          % restart at the result
        if f(z) < JR
            JR = f(z);
            ER = z(2)^2;
        end
    end
end
end

function J = overshootCost(p,th,z)
% z = [z1, sqrt(E)]: braking time (through a sigmoid) and overshoot,
% parametrized without bounds
Tb = th(3);
T2 = Tb/(1 + exp(-z(1)));       % braking time to the line + E
E  = z(2)^2;                    % overshoot
J  = curlForwardCost(p,[th(1) th(2) T2],p.xh + E) ...
   + phaseCost(p.mp,p.mu*p.g,E,0,0,Tb - T2);
end
