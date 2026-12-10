function prob = modelCurl(p)
%MODELCURL Curling toy example: a forced mass pushes an object (linear).
%   An extension of the double integrator (moving mass) of Kelly (2017).
%
%   Release time t1 and final time t2 are fixed (durations T1 = t1,
%   T2 = t2 - t1). Pusher (mass mp) and object (mass mo) slide with the same Coulomb
%   friction mu, which opposes the velocity. On the optimal branch all
%   velocities are non-negative, so the friction is the constant -mu g.
%   Phase 1 (contact, T1): pusher and object move together, s = position,
%       (mp + mo) s'' = u - mu (mp + mo) g,
%       contact force lambda = mo (s'' + mu g) = mo u/(mp + mo)   (kinetic event)
%   Release: lambda(uhat) = 0, i.e. uhat = 0.
%   Phase 2 (free, T2): both bodies, state [xp; xo; dxp; dxo]; the pusher
%       mp xp'' = u - mu mp g comes to rest at the hog line xh at t2, the
%       object xo'' = -mu g has no input and comes to rest at the target d
%       at t2. Its motion is therefore independent of the input and fixes
%       the release state [d - a T2^2/2; a T2] (a = mu g), so only the
%       pusher rows of phase 2 enter the linear problem (the object rows
%       would make it singular: they carry no input).
%   All conditions are linear. The EOM are derived in
%   examples/curl/dynamics/computeEOM.m; on the forward branch (sigma = 1)
%   they are affine, xdot = A x + B u + d, with A = f_x, B = f_u,
%   d = f(0,0).
%
%   prob (input of SOLVEEXACT):
%     prob.ph{i}       affine dynamics A, B, d of phase i
%     prob.T           phase durations [T1, T2]
%     prob.C, prob.b   boundary conditions C*X = b on the boundary vector
%                      X = [x1(0); x1(T1); x2(0); x2(T2); uhat]
%     prob.guardPhase  phase that ends with the input-dependent event
%     prob.lambda      contact force lambda(x,u)

loadDynamics('curl');

%% Parameters
param = [p.mp; p.mo; p.mu; p.g];  % order of computeEOM.m
sigma = 1;                        % forward sliding direction
a     = p.mu*p.g;                 % friction deceleration
x0    = zeros(2,1);               % expansion point of the affine dynamics
x02   = zeros(4,1);               % (phase 2: both bodies)
u0    = 0;
T1    = p.t1;                     % phase durations
T2    = p.t2 - p.t1;

%% --- Equations of Motion (AUTO-generated) ---
% phase 1: contact
s1.A = curl_f1_xAUTO(x0,u0,sigma,param);
s1.B = curl_f1_uAUTO(x0,u0,sigma,param);
s1.d = curl_f1AUTO(x0,u0,sigma,param);
% phase 2: both bodies [xp; xo; dxp; dxo]; pusher rows/columns [xp; dxp]
ip   = [1 3];
A2   = curl_f2_xAUTO(x02,u0,[sigma; sigma],param);
B2   = curl_f2_uAUTO(x02,u0,[sigma; sigma],param);
d2   = curl_f2AUTO(x02,u0,[sigma; sigma],param);
s2.A = A2(ip,ip);
s2.B = B2(ip);
s2.d = d2(ip);
% contact force lambda(x,u) = bL*u + cL
bL = curl_lambda_uAUTO(x0,u0,sigma,param);
cL = curl_lambdaAUTO(x0,u0,sigma,param);

%% --- Multiphase Problem ---
v  = a*T2;                  % release speed: the object stops at t2
sT = p.d - a*T2^2/2;        % release position: ... at the target d
prob.ph = {s1, s2};
prob.T  = [T1, T2];
prob.v  = v;
prob.sT = sT;
prob.guardPhase = 1;
prob.lambda = @(x,u) 0*x(1,:) + bL*u + cL;  % contact force

%% --- Boundary conditions C*X = b ---
% index of each block in X = [x1(0); x1(T1); x2(0); x2(T2); uhat]
i10 = 1:2;    % x1(0):  start
i1T = 3:4;    % x1(T1): release (end of the contact phase)
i20 = 5:6;    % x2(0):  release (start of the free phase)
i2T = 7:8;    % x2(T2): end
iuh = 9;      % uhat:   event input

C = zeros(9,9);
b = zeros(9,1);

% start at rest at 0
C(1:2,i10) = eye(2);

% release state [sT; v]: the object comes to rest at d at t2
C(3:4,i1T) = eye(2);
b(3:4)     = [sT; v];

% pusher continuous at the release: x2(0) - x1(T1) = 0
C(5:6,i20) = eye(2);
C(5:6,i1T) = -eye(2);

% pusher at rest at the hog line
C(7:8,i2T) = eye(2);
b(7)       = p.xh;

% event: contact force lambda(uhat) = bL*uhat + cL = 0
C(9,iuh) = bL;
b(9)     = -cL;

prob.C = C;
prob.b = b;
end
