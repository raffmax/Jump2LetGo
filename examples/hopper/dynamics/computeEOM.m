%% Symbolic Derivation of Equations of Motion (EOM)
% This script derives the Equations of Motion (EOM) using the Euler-Lagrange
% method for the articulated hopper, represented in floating base
% coordinates q = [y; alpha; beta]. Flight and stance share these
% coordinates: in stance, the foot is held at the origin by the contact
% force lambda, which enters the dynamics via the contact matrix W
% (no transformation into minimal coordinates). The dynamics are
% automatically generated and exported into MATLAB functions, which take
% the parameters as an input (see HOPPARAMS).
%
% The leg is modeled close to its mechanical design (Unitree Go1 URDF, no
% lumping): the rail carriage of mass M translates vertically; thigh and
% shank are rigid bodies with mass m_i, center of gravity (CoG) at the
% distance p_i along and d_i across the link from its proximal joint, and
% inertia I_i about the CoG; the foot is a point mass m_f at the end of the
% shank. The two joint motors sit at the hip axis (URDF): the thigh rotor
% on the carriage (absolute speed n_h*dalpha), the knee rotor on the thigh
% (absolute speed dalpha + n_k*dbeta), each with rotor inertia I_r. The
% parallel springs of the E-Go leg are not part of V here: HOPPERMODEL adds
% their (one-sided, softplus) torque as a generalized force.

%% Floating Base Variables
% Number of floating base variables and their symbolic definition
n = 3;  % Number of floating base variables
% (sym instead of syms: alpha is also a MATLAB function, and the script is
% run inside a function workspace by LOADDYNAMICS)
y      = sym('y', 'real');       % Generalized coordinates: hip height,
alpha  = sym('alpha', 'real');   % hip angle (thigh vs. vertical),
beta   = sym('beta', 'real');    % knee angle (shank vs. thigh)
dy     = sym('dy', 'real');      % Generalized velocities
dalpha = sym('dalpha', 'real');
dbeta  = sym('dbeta', 'real');
u1     = sym('u1', 'real');      % Input variables (hip torque,
u2     = sym('u2', 'real');      % knee torque)

q  = [y; alpha; beta];     % Generalized coordinates vector
dq = [dy; dalpha; dbeta];  % Generalized velocities vector
u  = [u1; u2];             % Generalized input vector

%% Model Parameters
% Define symbolic variables for the model's physical parameters
M_c  = sym('M_c', 'real');   % Mass of the rail carriage (body share, ab/ad link, rotors)
m_1  = sym('m_1', 'real');   % Thigh mass
m_2  = sym('m_2', 'real');   % Shank (calf) mass
m_f  = sym('m_f', 'real');   % Foot mass (point mass at the foot)
l1   = sym('l1', 'real');    % Thigh length
l2   = sym('l2', 'real');    % Shank length
p_1  = sym('p_1', 'real');   % Thigh CoG: distance along the thigh from the hip
d_1  = sym('d_1', 'real');   %            distance across the thigh
p_2  = sym('p_2', 'real');   % Shank CoG: distance along the shank from the knee
d_2  = sym('d_2', 'real');   %            distance across the shank
I_1  = sym('I_1', 'real');   % Thigh inertia about its CoG
I_2  = sym('I_2', 'real');   % Shank inertia about its CoG (incl. foot)
I_r  = sym('I_r', 'real');   % Rotor inertia of one joint motor
n_h  = sym('n_h', 'real');   % Gear ratio hip (thigh)
n_k  = sym('n_k', 'real');   % Gear ratio knee (calf, incl. linkage)
g    = sym('g', 'real');     % Gravitational acceleration
c    = sym('c', 'real');     % Viscous damping in hip and knee

param = [M_c; m_1; m_2; m_f; l1; l2; p_1; d_1; p_2; d_2; I_1; I_2; I_r; n_h; n_k; g; c];  % order of HOPPERMODEL

% Gravitational force vector
g_vec = [0; -g];

%% --- Kinematics ---
% Centers of gravity (CoG) and velocities computed via Jacobians

% Link directions (e: along the link, from the proximal joint; n: across)
Angle_1 = alpha;            % absolute angle of the thigh
Angle_2 = alpha + beta;     % absolute angle of the shank
e_1 = [sin(Angle_1); -cos(Angle_1)];  n_1 = [cos(Angle_1); sin(Angle_1)];
e_2 = [sin(Angle_2); -cos(Angle_2)];  n_2 = [cos(Angle_2); sin(Angle_2)];

% Positions
pos_Hip  = [0; y];                                % Hip on the vertical rail
pos_Knee = pos_Hip  + l1 * e_1;                   % Knee
pos_Foot = pos_Knee + l2 * e_2;                   % Point foot
CoG_1    = pos_Hip  + p_1 * e_1 + d_1 * n_1;      % CoG of the thigh
CoG_2    = pos_Knee + p_2 * e_2 + d_2 * n_2;      % CoG of the shank

% Center of mass (CoM)
m_tot   = M_c + m_1 + m_2 + m_f;                  % Total mass
pos_CoM = (M_c * pos_Hip + m_1 * CoG_1 + m_2 * CoG_2 + m_f * pos_Foot) / m_tot;

% Linear and angular velocities
d_pos_Hip  = jacobian(pos_Hip, q) * dq;   % Velocity of the carriage
d_CoG_1    = jacobian(CoG_1, q) * dq;     % Velocity of the thigh CoG
d_CoG_2    = jacobian(CoG_2, q) * dq;     % Velocity of the shank CoG
d_pos_Foot = jacobian(pos_Foot, q) * dq;  % Velocity of the foot
d_pos_CoM  = jacobian(pos_CoM, q) * dq;   % Velocity of the CoM
d_Angle_1  = jacobian(Angle_1, q) * dq;   % Angular velocity of the thigh
d_Angle_2  = jacobian(Angle_2, q) * dq;   % Angular velocity of the shank
w_rot_h    = n_h * dalpha;                % Thigh rotor (on the carriage)
w_rot_k    = dalpha + n_k * dbeta;        % Knee rotor (on the thigh)

%% --- Energies ---
% Define potential and kinetic energy expressions

% Potential Energy (gravity only; springs: see HOPPERMODEL)
V = - M_c * g_vec' * pos_Hip ...
    - m_1 * g_vec' * CoG_1 ...
    - m_2 * g_vec' * CoG_2 ...
    - m_f * g_vec' * pos_Foot;

% Kinetic Energy
T = 0.5 * ( M_c * sum(d_pos_Hip.^2) + ...
            m_1 * sum(d_CoG_1.^2) + I_1 * d_Angle_1^2 + ...
            m_2 * sum(d_CoG_2.^2) + I_2 * d_Angle_2^2 + ...
            m_f * sum(d_pos_Foot.^2) + ...
            I_r * w_rot_h^2 + I_r * w_rot_k^2 );

%% --- Euler-Lagrange Equations ---
% M * ddq + C + G = B * u - D * dq (+ W * lambda in stance)
% Derive mass matrix (M), Coriolis vector (C), and gravity vector (G)
% using Euler-Lagrange formalism.
[M, C, CMat, G] = eulerLagrange(T, V, q', dq');

B = sym([0 0; 1 0; 0 1]);  % Input matrix (hip torque on alpha, knee torque on beta)
D = diag([0, c, c]);       % Damping matrix

%% --- Contact Projection Matrices ---
% Compute the contact matrix for the foot and its time derivative

% Contact point of the foot (held at the origin in stance)
g_st = pos_Foot;

% Compute contact matrix (W) and its time derivative (W_dot)
[W, W_dot] = computeContactMatrix(g_st, q', dq');  % Foot contact matrix

% Stance dynamics in floating base coordinates (solved numerically for
% [ddq; lambda], index-1 form):
%   [ M,  -W ] [  ddq   ]   [ B*u - D*dq - G - C ]
%   [-W',  0 ] [ lambda ] = [ W_dot'*dq          ]
% Touchdown (plastic impact of the foot, velocities only):
%   [ M,  -W ] [  dq+   ]   [ M*dq- ]
%   [-W',  0 ] [ Lambda ] = [ 0     ]

%% Automatic Function Generation
% Generate MATLAB functions for the dynamics

x = [q; dq];  % State vector

% Generate MATLAB functions and export them to files
thisFile = mfilename('fullpath'); % Get the full path of the current script (computeEOM.m)
[thisFolder, ~, ~] = fileparts(thisFile);

targetFolder = fullfile(thisFolder, 'dynamics_AUTOgenerated'); % Create the full path to the target subfolder
% Optionally, create the folder if it does not exist
if ~exist(targetFolder, 'dir')
    mkdir(targetFolder);
end

% Generate the functions in the desired folder (prefix hop_ avoids name
% clashes with the curling example)
matlabFunction(M, 'File', fullfile(targetFolder, 'hop_MAUTO'), 'Vars', {x, param});
matlabFunction(C, 'File', fullfile(targetFolder, 'hop_CAUTO'), 'Vars', {x, param});
matlabFunction(G, 'File', fullfile(targetFolder, 'hop_GAUTO'), 'Vars', {x, param});
matlabFunction(B, 'File', fullfile(targetFolder, 'hop_BAUTO'), 'Vars', {x, param});
matlabFunction(D, 'File', fullfile(targetFolder, 'hop_DAUTO'), 'Vars', {x, param});
matlabFunction(W, 'File', fullfile(targetFolder, 'hop_WAUTO'), 'Vars', {x, param});
matlabFunction(W_dot, 'File', fullfile(targetFolder, 'hop_W_dotAUTO'), 'Vars', {x, param});

matlabFunction(pos_Foot, 'File', fullfile(targetFolder, 'hop_posFootAUTO'), 'Vars', {x, param});
matlabFunction([pos_CoM; d_pos_CoM], 'File', fullfile(targetFolder, 'hop_CoMAUTO'), 'Vars', {x, param});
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
