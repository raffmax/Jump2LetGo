function sol = solveExact(prob)
%SOLVEEXACT Exact minimum-energy solution of a multi-phase linear problem
%   with fixed phase durations prob.T.
%
%   Each phase i has xdot = A_i x + B_i u + d_i and cost 1/2 int u^2.
%   The optimal phase input is u_i(t) = B_i' expm(A_i'(T_i - t)) nu_i, so
%       x_i(T_i) = Phi_i x_i(0) + c_i + W_i nu_i,   J_i = 1/2 nu_i' W_i nu_i.
%   Boundary vector X = [x_1(0); x_1(T_1); ...; x_P(0); x_P(T_P); uhat],
%   coupled by prob.C * X = prob.b (resets, task, guards). The event input
%   uhat is a free variable that enters only the guard rows of prob.C.
%
%   The unknowns z = [X; nu_1; ...; nu_P] minimize the quadratic cost
%   sum_i J_i subject to the linear equations above, which is solved as one
%   linear (KKT) system.
%
%   sol fields: J, Ji (per phase), X, uhat, x0{i}, xT{i}, nu{i},
%     uPlus(i) = u_i(0^+), uMinus(i) = u_i(T_i^-), T, prob,
%     E{i} (transition data of EXACTPHASE).

%% Dimensions and index sets
P   = numel(prob.ph);                           % number of phases
nX  = size(prob.C,2);                           % length of the boundary vector X
ne  = numel(prob.guardPhase);                   % number of event inputs (last entries of X)
nx  = cellfun(@(s) size(s.A,1), prob.ph);       % state dimension of each phase
idx = boundaryIndex(nx);                        % position of x_i(0), x_i(T_i) in X
nNu = sum(nx);                                  % number of multipliers nu
nz  = nX + nNu;                                 % unknowns z = [X; nu]

%% Quadratic program: min 1/2 z' H z  s.t.  Aeq z = beq
H   = zeros(nz);
Aeq = [prob.C, zeros(size(prob.C,1),nNu)];      % boundary conditions C X = b
beq = prob.b;

off = nX;                                       % nu_i starts after this entry of z
for i = 1:P
    s = prob.ph{i};
    E = exactPhase(s.A,s.B,s.d,prob.T(i));      % Phi, c, W of the phase
    sol.E{i} = E;

    iNu = off + (1:nx(i));                      % position of nu_i in z
    sol.iNu{i} = iNu;
    H(iNu,iNu) = E.W;                           % cost 1/2 nu' W nu

    % dynamics: x(T) - Phi x(0) - W nu = c
    row = zeros(nx(i),nz);
    row(:,idx.x0{i}) = -E.Phi;
    row(:,idx.xT{i}) = eye(nx(i));
    row(:,iNu)       = -E.W;
    Aeq = [Aeq; row];          %#ok<AGROW>
    beq = [beq; E.c];          %#ok<AGROW>
    off = off + nx(i);
end

%% KKT system
K = [H, Aeq.'; Aeq, zeros(size(Aeq,1))];
z = K \ [zeros(nz,1); beq];
z = z(1:nz);                                    % drop the multipliers

%% Solution
sol.X    = z(1:nX);
sol.uhat = z(nX-ne+1:nX);
sol.J    = 0;
for i = 1:P
    s  = prob.ph{i};
    nu = z(sol.iNu{i});
    xT = sol.X(idx.xT{i});
    x0 = sol.X(idx.x0{i});

    sol.nu{i} = nu;
    sol.x0{i} = x0;
    sol.xT{i} = xT;
    sol.Ji(i) = 0.5*nu.'*sol.E{i}.W*nu;
    sol.J     = sol.J + sol.Ji(i);
    sol.uMinus(i) = s.B.'*nu;                           % u(T_i^-)
    sol.uPlus(i)  = s.B.'*expm(s.A.'*prob.T(i))*nu;     % u(0^+)
end
sol.T    = prob.T;
sol.prob = prob;
end

%% ------------------------------------------------------------------------
function idx = boundaryIndex(nx)
% positions of x_i(0) and x_i(T_i) in X = [x_1(0); x_1(T_1); x_2(0); ...]
off = 0;
for i = 1:numel(nx)
    idx.x0{i} = off + (1:nx(i));
    off = off + nx(i);
    idx.xT{i} = off + (1:nx(i));
    off = off + nx(i);
end
end
