function g = guessFromSol(s)
%GUESSFROMSOL Initial guess (functions of s in [0,1]) interpolated from a solution.
%   g = GUESSFROMSOL(sol) returns the guess struct of NLPSOLVE (T, x{j},
%   u{j}, uh{j}) from a solution of NLPSOLVE on any mesh (warm start).

g.T = s.T;
if isfield(s,'uh')
    g.uh = s.uh;                     % event inputs (used by NLPSOLVE if present)
end

for j = 1:numel(s.X)
    X = s.X{j};
    U = s.U{j};

    % normalized time of the state nodes and of the input values
    sx = linspace(0,1,size(X,2));
    if size(U,2) == size(X,2)
        su = sx;                             % Hermite-Simpson: inputs at the nodes
    else
        su = (sx(1:end-1)+sx(2:end))/2;      % ZOH: inputs at the interval midpoints
    end

    g.x{j} = @(t) interp1(sx,X.',t,'pchip').';
    g.u{j} = @(t) interp1(su,U.',t,'linear','extrap').';
end
end
