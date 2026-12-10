function [ocp,guess,H] = ocpHop(p)
%OCPHOP Articulated hopper hopping in place from apex to apex (3 phases).
%   [ocp,guess,H] = OCPHOP(p) returns the problem and an initial guess for
%   NLPSOLVE, and the model functions H of HOPPERMODEL.
%
%   Phase 1: flight (apex -> touchdown), kinematic event: foot height = 0.
%   Phase 2: stance, same floating base coordinates as flight, contact
%            force lambda in the dynamics; kinetic event: lambda_n = 0
%            (scalar). With the event input, only the force-sign
%            conditions lambda_n(u-) >= 0 >= lambda_n(u+) are imposed;
%            uhat is reconstructed after the solve from lambda = 0 (both
%            components, efull), which is unique and optimal (the event
%            multiplier vanishes).
%   Phase 3: flight (lift-off -> apex).
%   The EOM are derived in examples/hopper/dynamics/computeEOM.m (see HOPPERMODEL).
%   E-Go inequalities (HOPPARAMS) at all nodes and midpoints: joint torque limits, joint speed limits, joint ranges, knee
%   above ground.
%   All phase durations are free: the parallel springs give the stance a
%   natural duration, and the calf range (no straight knee) rules out
%   standing at zero torque.
%   Contact conditions at all stance nodes and midpoints: lambda_n >= 0 and
%   friction cone; touchdown impulse in the cone. The foot height in flight is checked
%   on the solution, not imposed: at touchdown, foot height >= 0 would
%   duplicate the event foot height = 0 (non-unique multipliers).
%   Task: periodic states, apex at t0 = 0 with the hip at height p.yApex
%   and zero vertical hip speed; leg pose and foot position are free.

import casadi.*

%% Model
H = hopperModel(p);
x = SX.sym('x',6);   % State vector x = [q; dq]
u = SX.sym('u',2);   % Input vector (hip and knee torque)
foot = H.footF(x);   % Position of the foot

%% --- Multiphase Problem ---
ocp.P  = 3;                       % number of phases
ocp.nx = [6 6 6];                 % state dimension of each phase
ocp.nu = 2;                       % input dimension
ocp.f  = {H.fF, H.fS, H.fF};      % dynamics: flight, stance, flight
ocp.reset = {H.impact, H.liftoff};

% events: touchdown (foot height = 0, state only) and lift-off (contact
% force = 0, depends on the input; lambda_n gives the force-sign
% conditions, lambda = 0 reconstructs uhat)
eTD = Function('eTD',{x},{foot(2)});
ocp.ev = {struct('type','state','fun',eTD), ...
          struct('type','input','fun',H.lamN,'efull',H.lamS,'adm',H.lamN)};

% boundary conditions
ocp.h = @(T,X0,XT) hopTask(H,p,X0,XT);

% path constraints c(x,u) >= 0: actuator and joint limits in all phases,
% in stance also lambda_n >= 0 and the friction cone
lam  = H.lamS(x,u);
cLam = [lam(2); p.mu*lam(2) - lam(1); p.mu*lam(2) + lam(1)];
cS   = Function('cS',{x,u},{[limits(p,x,u); cLam]});    % stance
cF   = Function('cF',{x,u},{limits(p,x,u)});            % flight
ocp.path = {cF, cS, cF};

% touchdown impulse in the friction cone
ocp.hineq = @(T,X0,XT) impulseCone(H,p,XT{1});

% running cost: electrical energy (HOPPARAMS), or 1/2 u'u if p.cost = 'effort'
if strcmp(p.cost,'electrical')
    lEl = Function('lEl',{x,u},{x(5:6)'*u + u'*diag(p.Kel)*u});
    ocp.L = {lEl, lEl, lEl};
end

% bounds on the phase durations
ocp.Tlb = p.Tlb*[1 1 1];
ocp.Tub = p.Tub*[1 1 1];

%% --- Initial Guess ---
% heuristic initial guess: bent leg, foot below the hip, zero inputs
a0  = p.a0;                                       % thigh angle
b0  = -a0 - asin(p.l1/p.l2*sin(a0));              % knee angle: foot below the hip
yTD = p.l1*cos(a0) + p.l2*cos(a0+b0);             % hip height at touchdown
yA  = p.yApex;                                    % hip height at apex
xA  = [yA; a0; b0; 0; 0; 0];                      % apex
xTD = [yTD; a0; b0; 0; 0; 0];                     % touchdown

guess.T = [0.1 0.15 0.1];            % flight from 5 cm, half a spring period
guess.x = {@(s) xA + (xTD-xA)*s, ...
           @(s) xTD + 0*s, ...
           @(s) xTD + (xA-xTD)*s};
guess.u = {@(s) zeros(2,numel(s)), ...
           @(s) zeros(2,numel(s)), ...
           @(s) zeros(2,numel(s))};
end

%% ------------------------------------------------------------------------
function r = hopTask(~,p,X0,XT)
% boundary conditions of the hopping task (t0 = 0 is fixed by NLPSOLVE)
r = [XT{3} - X0{1};        % all states periodic at apex
     X0{1}(1) - p.yApex;   % apex height of the hip
     X0{1}(4)];            % apex: vertical hip velocity zero
end

function c = limits(p,x,u)
% actuator and joint limits c >= 0, x = [y; alpha; beta; dy; dalpha; dbeta]
qd    = x(5:6);                         % joint speeds
kneeY = x(1) - p.l1*cos(x(2));          % knee height
c = [p.uMax - u;                        % torque limits
     p.uMax + u;
     p.qdMax - qd;                      % speed limits
     p.qdMax + qd;
     x(2) - p.alphaLim(1);              % thigh range
     p.alphaLim(2) - x(2);
     x(3) - p.betaLim(1);               % calf range
     p.betaLim(2) - x(3);
     kneeY];                            % knee above ground
end

function c = impulseCone(H,p,xTD)
% touchdown impulse L = [L_t; L_n]: L_n >= 0 and friction cone
L = H.impulse(xTD);
c = [L(2); p.mu*L(2) - L(1); p.mu*L(2) + L(1)];
end
