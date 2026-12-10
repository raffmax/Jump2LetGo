function [c,n] = hsCurve(sol)
%HSCURVE Input of a Hermite-Simpson solution over all phases.
%   [c,n] = HSCURVE(sol): c = [t u'] piecewise-quadratic curve (phases
%   separated by NaN rows), n = [t u'] values at nodes and midpoints.

s  = linspace(0,1,200);             % normalized time of the curve samples
t0 = 0;                             % start time of the phase
c  = [];
n  = [];
for j = 1:numel(sol.T)
    N  = size(sol.UM{j},2);         % number of intervals
    sn = linspace(0,1,2*N+1);       % nodes and midpoints
    m  = size(sol.U{j},1);          % input dimension
    c = [c; t0 + s.'*sol.T(j), inputCurve(sol,j,s).'; nan(1,1+m)]; %#ok<AGROW>
    n = [n; t0 + sn.'*sol.T(j), inputCurve(sol,j,sn).']; %#ok<AGROW>
    t0 = t0 + sol.T(j);
end
c(end,:) = [];                      % no NaN row after the last phase
end
