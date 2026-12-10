function C = curlOptimum(p)
%CURLOPTIMUM Exact optimal curling solution (indirect, closed form).
%   C = CURLOPTIMUM(p) with the release time p.t1 and the final time p.t2
%   fixed and both bodies at rest at t2.
%
%   Idea: after the release, the object slides freely with the
%   deceleration a = mu g and must come to rest at the target d exactly at
%   t2. This fixes the release speed and position,
%       v = a (t2 - t1),   s(t1) = d - a (t2 - t1)^2/2,
%   independently of the input. Both phases of the pusher then connect
%   known states, and each one is a block move with constant drift. With
%   the moved mass m, distance D, end speeds v0, v1 and duration T, its
%   minimal cost is
%       m^2 ( 6 (D - (v0 + v1) T/2)^2 / T^3 + (v1 - v0 + a T)^2 / (2 T) )
%   and its input is affine in time. No free parameter is left.
%
%   Also solves the Hermite-Simpson event transcription with N = 20 (warm
%   start of the coarse transcriptions in FIG2DATACURL).
%
%   C.th, C.T   [t1, v, t2 - t1] and phase durations
%   C.Jcf       closed-form cost (sum of the two block moves)
%   C.s, C.tr   exact solution and its sampled trajectories (SAMPLEEXACT)
%   C.p         parameters
%   C.sol.hs.event   direct solution, Hermite-Simpson, event input, N = 20

%% Abbreviations
a  = p.mu*p.g;       % friction deceleration [m/s^2]
M  = p.mp + p.mo;    % mass moved in phase 1: pusher and object [kg]
mp = p.mp;           % mass moved by the input in phase 2: pusher [kg]
T1 = p.t1;           % duration of phase 1 (contact) [s]
T2 = p.t2 - p.t1;    % duration of phase 2 (free) [s]

%% Release state, fixed by the object's free slide
v  = a*T2;                    % release speed
sT = p.d - a*T2^2/2;          % release position
assert(sT > 0 && sT < p.xh,'curlOptimum: release must lie between start and hog line');

%% Closed-form cost of the two block moves
blockCost = @(m,D,v0,v1,T) m^2*(6*(D - (v0 + v1)*T/2)^2/T^3 + (v1 - v0 + a*T)^2/(2*T));
Jcf = blockCost(M,sT,0,v,T1) + blockCost(mp,p.xh - sT,v,0,T2);

%% Exact trajectories
th   = [T1, v, T2];           % contact duration, release speed, braking duration
prob = modelCurl(p);          % linear two-phase problem
s    = solveExact(prob);

C.th  = th;
C.T   = prob.T;
C.Jcf = Jcf;
C.s   = s;
C.tr  = sampleExact(s,600);
C.p   = p;

%% Direct solution (warm start for the coarse meshes of Fig. 2)
[ocp,guess] = ocpCurl(p);
C.sol.hs.event = nlpSolve(ocp,20,'hs','event',guess);
end
