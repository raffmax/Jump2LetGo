function H = hopReference(p)
%HOPREFERENCE Reference solution of the hop in place (direct, fine mesh).
%   H = HOPREFERENCE(p) solves the hopper OCP (OCPHOP) with Hermite-Simpson
%   and a separate event input on N = 40, 80 and NREF = 200 intervals
%   per phase, each warm-started from the previous one (a few minutes). Then
%   solves Hermite-Simpson with event input and with common input on
%   Nplot = 10 intervals (the meshes drawn in Fig. 2), warm-started from
%   the reference.
%
%   H.ref     reference solution (N = NREF)
%   H.p, H.NREF, H.Nplot
%   H.sol.hs.event, H.sol.hs.shared   Hermite-Simpson solutions, N = Nplot

[ocp,guess] = ocpHop(p);
H.NREF  = 200;       % intervals per phase of the reference (= warm-start mesh)
H.Nplot = 10;        % intervals per phase of the meshes shown in Fig. 2
H.p     = p;

%% Reference: continuation over finer meshes from the heuristic guess
s = nlpSolve(ocp,40,'hs','event',guess);
for N = [80 H.NREF]
    s = nlpSolve(ocp,N,'hs','event',guessFromSol(s));
end
H.ref = s;

%% Coarse solutions of Fig. 2 (warm start from the reference)
gw = guessFromSol(s);
H.sol.hs.event  = nlpSolve(ocp,H.Nplot,'hs','event',gw);
H.sol.hs.shared = nlpSolve(ocp,H.Nplot,'hs','shared',gw);
end
