function tol = studyTol()
%STUDYTOL IPOPT tolerance of all solves.
%   tol = STUDYTOL() returns IPOPT's default, 1e-8 (tol and acceptable_tol,
%   see NLPSOLVE). It equals the default of NLPSOLVE, so the references
%   (curling optimum, hopper reference with N = 200), the meshes of Fig. 2
%   and the studies of Fig. 3 (convergence, iterations, gap check) are all
%   solved to the same tolerance.
tol = 1e-8;
end
