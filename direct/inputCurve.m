function u = inputCurve(sol,j,s)
%INPUTCURVE Input of phase j of a direct solution at normalized times s in [0,1].
%   ZOH: piecewise constant. Hermite-Simpson: piecewise quadratic through the
%   node, midpoint and node inputs of each interval.

U = sol.U{j};
s = s(:).';

if strcmp(sol.scheme,'zoh')
    N = size(U,2);                 % number of intervals
    k = min(floor(s*N)+1,N);       % interval of each s
    u = U(:,k);
else
    UM = sol.UM{j};
    N  = size(UM,2);               % number of intervals
    k  = min(floor(s*N)+1,N);      % interval of each s
    th = s*N - (k-1);              % local coordinate in [0,1]

    % Lagrange polynomials for the nodes 0, 1/2, 1
    L0 = 2*(th-0.5).*(th-1);
    Lm = -4*th.*(th-1);
    L1 = 2*th.*(th-0.5);
    u  = U(:,k).*L0 + UM(:,k).*Lm + U(:,k+1).*L1;
end
end
