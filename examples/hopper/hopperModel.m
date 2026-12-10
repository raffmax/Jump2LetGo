function H = hopperModel(p)
%HOPPERMODEL Articulated hopper with knee and point foot (CasADi functions).
%
%   Single leg on a vertical test rail: carriage (mass M) with the hip at
%   height y; thigh (length l1) and shank (length l2) are rigid bodies with
%   their own mass, center of gravity and inertia (Go1 URDF, no lumping);
%   point foot of mass mf. Inputs: hip torque u(1) on the hip angle alpha (thigh vs.
%   vertical), knee torque u(2) on the knee angle beta (shank vs. thigh).
%   One-sided parallel springs (PEAs) act in hip and knee (smooth softplus
%   torque, E-Go eq. (13)), together with small joint damping and the
%   inertia of the motor rotors. Parameters: one leg of the
%   Delft E-Go (Unitree Go1 with PEAs) in SI units (see HOPPARAMS).
%
%   Both phases use the same floating base coordinates q = [y; alpha; beta]
%   and state x = [q; dq]. In stance, the foot is held at the origin by the
%   contact force lambda = [lambda_t; lambda_n], which enters the dynamics:
%       M(q) ddq + C(q,dq) + G(q) = B u + S(q) - D dq + W(q) lambda,
%       W(q)' ddq + W_dot(q,dq)' dq = 0.
%   Both equations are solved together for [ddq; lambda] (index-1 form).
%   The EOM are derived in examples/hopper/dynamics/computeEOM.m; the
%   spring torque S(q) is added here.

import casadi.*
loadDynamics('hopper');

%% Variables and Parameters
param = [p.M; p.m1; p.m2; p.mf; p.l1; p.l2; p.p1; p.d1; p.p2; p.d2; ...
         p.I1; p.I2; p.Ir; p.gr(1); p.gr(2); p.g; p.c];  % order of computeEOM.m
x  = SX.sym('x', 6);  % State vector x = [q; dq]
u  = SX.sym('u', 2);  % Input vector (hip and knee torque)
q  = x(1:3);          % Generalized coordinates
dq = x(4:6);          % Generalized velocities

%% --- Equations of Motion (AUTO-generated) ---
M     = hop_MAUTO(x, param);      % Mass matrix
C     = hop_CAUTO(x, param);      % Coriolis vector
G     = hop_GAUTO(x, param);      % Gravity vector
B     = hop_BAUTO(x, param);      % Input matrix
D     = hop_DAUTO(x, param);      % Damping matrix
W     = hop_WAUTO(x, param);      % Contact matrix of the foot
W_dot = hop_W_dotAUTO(x, param);  % Time derivative of the contact matrix

% Parallel springs (one-sided, softplus): the thigh spring pulls alpha back
% for alpha > alpha0, the calf spring pushes beta back for beta < beta0
sp = @(k,s,d) k/s*log(1 + exp(s*d));
tauTh = sp(p.kS(1), p.sS(1), q(2) - p.q0(1));
tauCa = sp(p.kS(2), p.sS(2), p.q0(2) - q(3));
S     = [0; -tauTh; tauCa];       % generalized spring force

pos_Foot = hop_posFootAUTO(x, param);  % Position of the foot
CoM      = hop_CoMAUTO(x, param);      % [pos_CoM; d_pos_CoM]

%% --- Flight: unconstrained floating dynamics ---
ddq = solve(M, B*u + S - D*dq - G - C);
H.fF    = Function('fF', {x,u}, {[dq; ddq]});
H.footF = Function('footF', {x}, {pos_Foot});
H.comF  = Function('comF', {x}, {CoM([2,4])});  % [CoM height; vertical CoM velocity]

%% --- Stance: floating dynamics, foot held at the origin by lambda ---
MCON = [M, -W; -W', SX.zeros(2,2)];
res  = solve(MCON, [B*u + S - D*dq - G - C; W_dot'*dq]);
ddqS = res(1:3);  % Accelerations
lam  = res(4:5);  % Contact force [lambda_t; lambda_n]
H.fS   = Function('fS', {x,u}, {[dq; ddqS]});
H.lamS = Function('lamS', {x,u}, {lam});
H.lamN = Function('lamN', {x,u}, {lam(2)});

%% --- Touchdown: plastic impact of the foot, flight -> stance ---
% velocities only; Lambda is the contact impulse
res      = solve(MCON, [M*dq; 0; 0]);
Delta_dq = res(1:3);  % Post-impact velocities
Lambda   = res(4:5);  % Contact impulse
H.impact  = Function('impact', {x}, {[q; Delta_dq]});
H.impulse = Function('impulse', {x}, {Lambda});

%% --- Lift-off: stance -> flight (identity, the state is continuous) ---
H.liftoff = Function('liftoff', {x}, {x});
H.p = p;
end
