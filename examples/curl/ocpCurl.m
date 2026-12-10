function [ocp,guess] = ocpCurl(p,forward)
%OCPCURL CasADi multiphase description of the curling example.
%   [ocp,guess] = OCPCURL(p) returns the problem and an initial guess for
%   NLPSOLVE. Release time t1 and final time t2 are fixed (phase durations
%   [t1, t2 - t1]). Phase 1 (contact) has the common state [s; ds],
%   phase 2 (free) the state of both bodies [xp; xo; dxp; dxo]; the
%   release copies the contact state to both. Both bodies start at rest at
%   0 and end at rest at t2: the pusher at the hog line, the object at the
%   target. No path constraints are imposed. Coulomb friction opposes the
%   velocity of each body in both directions, so solutions in which the
%   pusher crosses the hog line and returns are modeled correctly; with
%   the parameters of CURLPARAMS, the optimum moves forward monotonically.
%   The EOM are derived in examples/curl/dynamics/computeEOM.m.
%
%   [ocp,guess] = OCPCURL(p,true) restricts the problem to forward motion,
%   which contains the optimum: friction acts in the forward-sliding
%   direction, and the path constraints v >= 0 (both bodies, all phases)
%   and lambda >= 0 (contact force during the push) are imposed at all
%   nodes and midpoints. This removes the friction sign switch, which makes
%   the NLP non-smooth: with it, ZOH with a common input does not converge
%   on N = 6..8 (IPOPT cycles at the switch). Wherever the switched model
%   converges to forward motion, both give the same solution.

if nargin < 2
    forward = false;
end
import casadi.*
loadDynamics('curl');

%% Variables and Parameters
param = [p.mp; p.mo; p.mu; p.g];  % order of computeEOM.m
x  = SX.sym('x',2);               % State of phase 1: [s; ds]
x2 = SX.sym('x2',4);              % State of phase 2: [xp; xo; dxp; dxo]
u  = SX.sym('u',1);               % Input (force on the pusher)

% kinetic friction direction; at rest (v = 0) the forward-sliding value is
% used, which holds at the start and when the pusher stops at the line
% (the small tolerance only absorbs round-off of the rest conditions)
if forward
    sigma  = 1;                                % forward sliding (v >= 0 imposed below)
    sigma2 = [1; 1];
else
    sigma  = if_else(x(2) >= -1e-9, 1, -1);
    sigma2 = [if_else(x2(3) >= -1e-9, 1, -1); if_else(x2(4) >= -1e-9, 1, -1)];
end

%% --- Equations of Motion (AUTO-generated) ---
f1  = Function('f1',{x,u},{curl_f1AUTO(x,u,sigma,param)});         % contact
f2  = Function('f2',{x2,u},{curl_f2AUTO(x2,u,sigma2,param)});      % free bodies
lam = Function('lambda',{x,u},{curl_lambdaAUTO(x,u,sigma,param)}); % contact force
g   = Function('g',{x},{curl_gAUTO(x)});                           % release

%% --- Multiphase Problem ---
ocp.P  = 2;         % number of phases
ocp.nx = [2 4];     % state dimension of each phase
ocp.nu = 1;         % input dimension
ocp.f  = {f1, f2};  % dynamics
ocp.reset = {g};    % reset map at the release

% release: input-dependent event lambda = 0; lambda also gives the
% force-sign conditions (lambda >= 0 before, lambda <= 0 after the release);
% with a scalar input, uhat follows uniquely (interpolation)
ocp.ev = {struct('type','input','fun',lam,'adm',lam)};

% fixed phase durations, imposed as equality (IPOPT would relax equal
% bounds by ~1e-8)
Tfix = [p.t1, p.t2 - p.t1];

% boundary conditions h = 0
ocp.h = @(T,X0,XT) [X0{1};                                  % both at rest at 0
                    XT{2} - [p.xh; p.d; 0; 0];              % at rest at t2: pusher at the
                                                            % hog line, object at the target
                    T(:) - Tfix(:)];                        % fixed phase durations

% bounds on the durations (inactive safeguards)
ocp.Tlb = 0.5*Tfix;
ocp.Tub = 2*Tfix;

% forward motion: v >= 0 for both bodies, contact force lambda >= 0 during
% the push (at nodes and midpoints)
if forward
    xs1 = SX.sym('xs1',2);
    xs2 = SX.sym('xs2',4);
    us  = SX.sym('us',1);
    ocp.path = {Function('c1',{xs1,us},{[xs1(2); lam(xs1,us)]}), ...
                Function('c2',{xs2,us},{xs2(3:4)})};
end

%% --- Initial Guess ---
% kinematically consistent guess: constant acceleration to the release at
% s0, then constant deceleration to rest at t2 of the pusher at the hog
% line and of the object at the target, equal speed v0 at the release
% (s0 = xh t1/t2); zero input. All functions of s in [0,1].
s0 = p.xh*Tfix(1)/sum(Tfix);   % release position
v0 = 2*s0/Tfix(1);             % release speed

guess.T = Tfix;
guess.x = {@(s) [s0*s.^2; v0*s], ...
           @(s) [s0 + (p.xh - s0)*(2*s - s.^2); ...
                 s0 + (p.d  - s0)*(2*s - s.^2); ...
                 2*(p.xh - s0)/Tfix(2)*(1 - s); ...
                 2*(p.d  - s0)/Tfix(2)*(1 - s)]};
guess.u = {@(s) 0*s, ...
           @(s) 0*s};
end
