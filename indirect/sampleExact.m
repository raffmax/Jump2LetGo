function tr = sampleExact(sol,nPts)
%SAMPLEEXACT Closed-form state/input trajectories of a SOLVEEXACT result.
%   tr = SAMPLEEXACT(sol,nPts) evaluates every phase at nPts equidistant
%   times:
%       x(t) = Phi(t) x0 + c(t) + W(t) expm(A'(T-t)) nu,
%       u(t) = B' expm(A'(T-t)) nu.
%   tr.t{i} (global time), tr.x{i}, tr.u{i} are the samples of phase i.

prob = sol.prob;
t0 = 0;                                  % start time of the phase
for i = 1:numel(prob.ph)
    s = prob.ph{i};
    T = prob.T(i);
    t = linspace(0,T,nPts);              % time since the start of the phase
    x = zeros(size(s.A,1),nPts);
    u = zeros(1,nPts);
    for k = 1:nPts
        E   = exactPhase(s.A,s.B,s.d,t(k));          % transition data over [0,t]
        lam = expm(s.A.'*(T - t(k)))*sol.nu{i};      % (negative) costate at t
        x(:,k) = E.Phi*sol.x0{i} + E.c + E.W*lam;
        u(k)   = s.B.'*lam;
    end
    tr.t{i} = t0 + t;
    tr.x{i} = x;
    tr.u{i} = u;
    t0 = t0 + T;
end
end
