function P = exactPhase(A,B,d,T)
%EXACTPHASE Exact transition data of xdot = A x + B u + d over [0,T].
%   P.Phi = expm(A T), P.c = int_0^T expm(A s) d ds and the controllability
%   Gramian P.W = int_0^T expm(A s) B B' expm(A' s) ds (Van Loan's method:
%   both integrals are blocks of the exponential of an augmented matrix).

n = size(A,1);

% transition matrix and affine term: expm([A d; 0 0] T) = [Phi c; 0 1]
E = expm([A, d; zeros(1,n+1)]*T);
P.Phi = E(1:n,1:n);
P.c   = E(1:n,n+1);

% Gramian: expm([-A BB'; 0 A'] T) = [F11 F12; 0 F22],  W = F22' F12
F = expm([-A, B*B.'; zeros(n), A.']*T);
W = F(n+1:end,n+1:end).' * F(1:n,n+1:end);
P.W = 0.5*(W + W.');             % remove the round-off asymmetry
end
