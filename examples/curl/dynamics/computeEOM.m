%% Symbolic Derivation of Equations of Motion (EOM)
% This script derives the Equations of Motion (EOM) using the Euler-Lagrange
% method for the curling example (a forced pusher pushes an object),
% represented in floating base coordinates q = [xp; xo]. It also includes
% the transformation of the EOM into minimal coordinates of both phases
% and the computation of their derivatives. The dynamics are automatically
% generated and exported into MATLAB functions, which take the parameters
% as an input (see CURLPARAMS).
%   Phase 1 (contact): pusher and object move together, z = s.
%   Phase 2 (free):    both bodies, z = q = [xp; xo]; the input acts on
%                      the pusher only, the object slides freely.
% Coulomb friction opposes the velocity; sigma = +-1 is the sliding
% direction (phase 1: of both bodies; phase 2: sigma = [sigma_p; sigma_o]).

%% Floating Base Variables
% Number of floating base variables and their symbolic definition
n = 2;  % Number of floating base variables
% (sym instead of syms: the script is run inside a function workspace by
% LOADDYNAMICS)
xp    = sym('xp', 'real');     % Generalized coordinates (pusher,
xo    = sym('xo', 'real');     % object)
dxp   = sym('dxp', 'real');    % Generalized velocities
dxo   = sym('dxo', 'real');
u     = sym('u', 'real');      % Input variable (force on the pusher)
sigma = sym('sigma', 'real');  % Sliding direction (sign of the velocity)

q  = [xp; xo];    % Generalized coordinates vector
dq = [dxp; dxo];  % Generalized velocities vector

%% Model Parameters
% Define symbolic variables for the model's physical parameters
m_p = sym('m_p', 'real');  % Mass of the pusher
m_o = sym('m_o', 'real');  % Mass of the object
mu  = sym('mu', 'real');   % Coulomb friction coefficient (pusher and object)
g   = sym('g', 'real');    % Gravitational acceleration

param = [m_p; m_o; mu; g];  % Parameter vector

%% --- Kinematics ---
% Positions of the bodies on the (horizontal) ice and their velocities

pos_Pusher = xp;  % Position of the pusher
pos_Object = xo;  % Position of the object

d_pos_Pusher = jacobian(pos_Pusher, q) * dq;  % Velocity of the pusher
d_pos_Object = jacobian(pos_Object, q) * dq;  % Velocity of the object

%% --- Energies ---
% Define potential and kinetic energy expressions

% Potential Energy (horizontal motion: no change in height)
V = sym(0);

% Kinetic Energy
T = 0.5 * ( m_p * d_pos_Pusher^2 + ...
            m_o * d_pos_Object^2 );

%% --- Euler-Lagrange Equations ---
% M * ddq + C + G = B * u - F * sigma (+ W * lambda in contact)
% Derive mass matrix (M), Coriolis vector (C), and gravity vector (G) using
% Euler-Lagrange formalism.
[M, C, CMat, G] = eulerLagrange(T, V, q', dq');

B = sym([1; 0]);           % Input matrix (force acts on the pusher)
F = mu * g * [m_p; m_o];   % Coulomb friction forces (opposing the sliding direction)

%% --- Contact Projection Matrices ---
% Compute the contact matrix for the pusher-object contact and its derivative

% Contact constraint: gap between pusher and object is zero
g_c = pos_Object - pos_Pusher;

% Compute contact matrix (W) and its time derivative (W_dot)
[W, W_dot] = computeContactMatrix(g_c, q', dq');  % Contact matrix

%% Transformation into Minimal Coordinates
% Transform the dynamics of both phases into minimal coordinates

s   = sym('s', 'real');    % Minimal coordinate (phase 1)
ds  = sym('ds', 'real');   % and its derivative
dds = sym('dds', 'real');  % Acceleration in minimal coordinates

% --- Phase 1 (contact): q = [s; s] ---
z  = s;
dz = ds;
q_z    = [s; s];
BTrafo = jacobian(q_z, z);  % Transformation matrix
dq_z   = BTrafo * dz;

% Compute time derivative of transformation matrix
BdtTrafo = BTrafo;
for i = 1:size(BdtTrafo,1)
    for j = 1:size(BdtTrafo,2)
        BdtTrafo(i,j) = jacobian(BdtTrafo(i,j), z) * dz;
    end
end

% Minimal coordinate mass matrix, Coriolis term, gravity, input, friction
M_min = simplify(BTrafo' * subs(M, q, q_z) * BTrafo);
c_min = simplify(BTrafo' * subs(C, [q; dq], [q_z; dq_z]) + BTrafo' * subs(M, q, q_z) * BdtTrafo * dz);
G_min = simplify(BTrafo' * subs(G, q, q_z));
B_min = simplify(BTrafo' * B);
F_min = simplify(BTrafo' * F);

% Minimal coordinate system dynamics
f1_min = [dz; simplify(M_min \ (B_min * u - F_min * sigma - G_min - c_min))];

% Contact force from the floating base dynamics with ddq = BTrafo * dds:
%   M * ddq + C + G = B * u - F * sigma + W * lambda  (object row)
ddq_z    = BTrafo * dds + BdtTrafo * dz;
EOM_z    = subs(M * ddq_z + C + G - B * u + F * sigma, [q; dq], [q_z; dq_z]);
lambda   = simplify(W(2) \ EOM_z(2));                     % object row
lambda   = simplify(subs(lambda, dds, f1_min(2)));        % contact force

% --- Phase 2 (free): both bodies, z = q = [xp; xo] ---
% The object is released (lambda = 0); each body slides with its own
% direction sigma2 = [sigma_p; sigma_o].
sigma2 = [sym('sigma_p', 'real'); sym('sigma_o', 'real')];
f2_min = [dq; simplify(M \ (B * u - F .* sigma2 - G - C))];

% --- Release: phase 1 -> phase 2 (both bodies continuous) ---
g_min = [s; s; ds; ds];

%% Automatic Function Generation
% Generate MATLAB functions for the dynamics and their derivatives

x  = [z; dz];   % State vector of phase 1 (contact)
x2 = [q; dq];   % State vector of phase 2 (free): [xp; xo; dxp; dxo]

df1dx = jacobian(f1_min, x);    % Jacobian of f1 with respect to x
df1du = jacobian(f1_min, u);    % Jacobian of f1 with respect to u
df2dx = jacobian(f2_min, x2);   % Jacobian of f2 with respect to x2
df2du = jacobian(f2_min, u);    % Jacobian of f2 with respect to u
dlambdadu = jacobian(lambda, u);  % Jacobian of lambda with respect to u

% Generate MATLAB functions and export them to files
thisFile = mfilename('fullpath'); % Get the full path of the current script (computeEOM.m)
[thisFolder, ~, ~] = fileparts(thisFile);

targetFolder = fullfile(thisFolder, 'dynamics_AUTOgenerated'); % Create the full path to the target subfolder
% Optionally, create the folder if it does not exist
if ~exist(targetFolder, 'dir')
    mkdir(targetFolder);
end

% Generate the functions in the desired folder (prefix curl_ avoids name
% clashes with the hopper example)
matlabFunction(f1_min, 'File', fullfile(targetFolder, 'curl_f1AUTO'), 'Vars', {x, u, sigma, param});
matlabFunction(df1dx, 'File', fullfile(targetFolder, 'curl_f1_xAUTO'), 'Vars', {x, u, sigma, param});
matlabFunction(df1du, 'File', fullfile(targetFolder, 'curl_f1_uAUTO'), 'Vars', {x, u, sigma, param});
matlabFunction(f2_min, 'File', fullfile(targetFolder, 'curl_f2AUTO'), 'Vars', {x2, u, sigma2, param});
matlabFunction(df2dx, 'File', fullfile(targetFolder, 'curl_f2_xAUTO'), 'Vars', {x2, u, sigma2, param});
matlabFunction(df2du, 'File', fullfile(targetFolder, 'curl_f2_uAUTO'), 'Vars', {x2, u, sigma2, param});
matlabFunction(lambda, 'File', fullfile(targetFolder, 'curl_lambdaAUTO'), 'Vars', {x, u, sigma, param});
matlabFunction(dlambdadu, 'File', fullfile(targetFolder, 'curl_lambda_uAUTO'), 'Vars', {x, u, sigma, param});
matlabFunction(g_min, 'File', fullfile(targetFolder, 'curl_gAUTO'), 'Vars', {x});
rehash;

%% Helper Functions

function [M, C, CMat, G] = eulerLagrange(T, V, q, dq)
    % Compute the mass matrix (M), Coriolis forces (C), and gravity vector (G)
    % using the Euler-Lagrange formalism.

    % Lagrangian (T - V)
    L = simplify(T - V);

    % Partial derivatives
    dT_dq   = jacobian(T, q).';  % Partial derivative of kinetic energy w.r.t. q
    dV_dq   = jacobian(V, q).';  % Partial derivative of potential energy w.r.t. q
    dL_dqdt = jacobian(L, dq).'; % Partial derivative of Lagrangian w.r.t. dq

    % Time derivative of dL/dqdt
    dd_L_dqdt2  = jacobian(dL_dqdt, dq);
    d_dLdqdt_dq = jacobian(dL_dqdt, q);

    % Assign matrices
    M = simplify(dd_L_dqdt2);  % Mass matrix
    CMat = -simplify(expand(jacobian(0.5 * dq * M, q).' - d_dLdqdt_dq));  % Coriolis matrix (expanded form)
    C = -simplify(expand(dT_dq - d_dLdqdt_dq * dq.'));  % Coriolis vector
    G = simplify(expand(dV_dq));  % Gravity vector
end

function [W, W_dot] = computeContactMatrix(con, q, dq)
    % Compute the contact projection matrix W and its time derivative W_dot
    % for a given constraint 'con'.

    W = jacobian(con, q)';  % Contact matrix
    W_dot = W;

    % Compute time derivative of each column of W
    for j = 1:size(W, 2)
        W_dot(:, j) = jacobian(W(:, j), q) * dq';  % Time derivative of contact matrix
    end
end
