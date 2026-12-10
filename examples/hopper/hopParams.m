function p = hopParams()
%HOPPARAMS One leg of the Delft E-Go (Unitree Go1 with parallel elastic
%   actuators, PEAs) as a planar hopper (SI units): a single leg on a
%   vertical test rail. The rail carriage is loaded with a quarter of the
%   robot (as in pronking, all four legs in phase); the rail takes the
%   horizontal force and the pitch moment. Sources:
%   [1] J. Ding et al., "Quadrupedal locomotion with parallel compliance:
%       E-Go design, modeling, and control", IEEE/ASME Trans. Mechatron.
%       29(4), 2024: Table I (spring constants, spring rest
%       angles = homing pose, torque limits, link lengths), eqs. (12)-(13)
%       (one-sided spring torque, softplus), PEA add-ons about 1.5 kg.
%   [2] Unitree Go1 URDF, unitreerobotics/unitree_ros,
%       robots/go1_description/urdf/go1.urdf (front-right leg): trunk
%       5.204 kg; hip (ab/ad) link 0.591 kg; thigh 0.92 kg, COM
%       (x,z) = (-0.003342, -0.033451) m in the thigh frame, iyy =
%       4.4857e-3 kg m^2; calf 0.135862 kg, COM (0.006197, -0.116695) m in
%       the calf frame, iyy = 1.1004e-3 kg m^2; foot 0.06 kg, iyy = 9.6e-6
%       kg m^2, at the end of the calf; 3 rotors per leg, 0.089 kg each,
%       iyy = 1.11842e-4 kg m^2, all at the hip axis (thigh rotor on the
%       ab/ad link, calf rotor on the thigh); joint ranges, speed limits.
%   [3] Unitree, Go1 product page and joint motor data sheet
%       (unitree.com/go1, unitree.com/go1/motor): reduction ratio 6.33,
%       23.7 Nm, 30 rad/s; knee joint "C1-8 x 1.5 ratio", 35.55 Nm,
%       consistent with [2] (effort 35.55/23.7, speed 30.1/20.06); joint
%       ranges thigh -39..257 deg, shank -161..-51 deg as in [2]. The knee
%       torque limit is taken from [1, Table I] (31.5 Nm, below 35.55 Nm).
%   No lumping: thigh and shank are rigid bodies with their URDF mass,
%   CoG and inertia (see dynamics/computeEOM.m); the carriage mass M
%   carries the body share (trunk + PEA add-ons), the ab/ad link and the
%   rotor masses, which all translate with the hip. The model x axis points
%   backward (URDF -x), so that alpha > 0 moves the knee to +x: a CoG at
%   (x,z) in a link frame lies p = -z along and d = -x across the link.
%   Angles as in [1, Fig. 6]: alpha = thigh angle, beta = calf angle; the
%   foot is below the hip for beta = -2*alpha. Not modeled: ab/ad motion,
%   body pitch, foot radius, dry friction, motor voltage limits.

%% Geometry, masses and inertias [1,2]
p.l1 = 0.213;                       % thigh length [m]
p.l2 = 0.213;                       % calf length [m]
p.m1 = 0.92;                        % thigh mass [kg]
p.p1 = 0.033451;                    % thigh CoG along the thigh [m]
p.d1 = 0.003342;                    % thigh CoG across the thigh [m]
p.I1 = 4.485671726e-3;              % thigh inertia about its CoG [kg m^2]
p.m2 = 0.135862;                    % calf mass [kg]
p.p2 = 0.116695;                    % calf CoG along the calf [m]
p.d2 = -0.006197;                   % calf CoG across the calf [m]
p.I2 = 1.100428748e-3 + 9.6e-6;     % calf + foot inertia about own CoG [kg m^2]
p.mf = 0.06;                        % foot mass, point mass at the foot [kg]
mBody = (5.204 + 1.5)/4;            % trunk + PEA add-ons, per leg
p.M  = mBody + 0.591 + 3*0.089;     % rail carriage: body share, ab/ad link,
                                    % rotors (2.53 kg)
p.g  = 9.81;                        % gravitational acceleration [m/s^2]

%% Drive [2,3]: both rotors at the hip axis (thigh rotor on the carriage,
% knee rotor on the thigh), rotor inertia I_r, gear ratios n
p.Ir = 1.11842e-4;                  % rotor inertia about its axis [kg m^2]
p.gr = [6.33; 6.33*1.5];            % gear ratio hip (thigh), knee (calf)
p.c  = 0.3;                         % joint damping [Nms/rad] (assumed: viscous
                                    % gearbox friction). The motors replace what
                                    % it dissipates: with c = 0.05 the optimal
                                    % electrical energy per hop drops from 5.64 J
                                    % to 1.47 J (N = 80). With the effort cost
                                    % 1/2 u'u, below about 0.06 the knee collapses
                                    % freely after touchdown and lambda_n >= 0 is
                                    % active at the start of stance.

%% Parallel springs [1, Table I, eq. (13)]
% one-sided: the thigh spring is tensioned for alpha > alpha0, the calf
% spring for beta < beta0 (squatting); smooth softplus torque
%   tau = k/s*log(1 + exp(s*dq)),  dq = deflection into the tensioned side,
% s = k of Table I (numerically, in 1/rad) reproduces eq. (13) of [1].
% Both sagittal springs are engaged (E-Go "spring" configuration of [1,
% Fig. 12]; the hip ab/ad spring of Table I, 23 Nm/rad, acts out of plane).
% With the foot below the hip, the thigh spring torque that the hip motor
% does not cancel goes into a tangential contact force, which the test
% rail takes up (see mu below).
p.kS = [42; 21];                    % spring constants thigh, calf [Nm/rad]
p.q0 = [0.72; -1.44];               % rest angles = homing pose [rad]
p.sS = [42; 21];                    % softplus sharpness [1/rad]

%% Inequality constraints [1,2]
p.uMax  = [23.7; 31.5];             % joint torque limits [Nm] [1, Table I]
p.qdMax = [30.1; 20.06];            % joint speed limits [rad/s] [2]
p.alphaLim = [-0.686 4.501];        % thigh range [rad] [2]
p.betaLim  = [-2.818 -0.888];       % calf range [rad] [2] (no straight knee)
p.mu = 0.8;                         % ground friction (assumed: rubber foot on a
                                    % high-friction mat), chosen so that the foot
                                    % does not slip: the optimum needs at most
                                    % |lambda_t|/lambda_n = 0.62 in stance and
                                    % 0.25 for the touchdown impulse, so no cone
                                    % constraint is active.

%% Cost: electrical energy of both joint motors
%   l = dalpha*u1 + dbeta*u2 + u'*K*u,  K = diag(r/(kt*n_j)^2)
% mechanical joint power plus copper loss r*i^2 with the motor current
% i = u/(kt*n_j) (kt: torque constant at the rotor). Negative power is
% recovered (regeneration, as in a smooth cost). The winding resistance of
% the Go1 motor is not published; the copper loss coefficient at the rotor,
% r/kt^2 = 25 W/(Nm)^2, is that identified for the Unitree A1 motor from its
% characteristic curve (Yang et al., "Fast and efficient locomotion via
% learned gait transitions", CoRL 2021, App. B.2), here with the Go1 gear
% ratios: K = 25/n_j^2 = [0.624; 0.277] W/(Nm)^2.
% p.cost = 'effort' restores l = 1/2 u'u.
p.cost  = 'electrical';
p.rkt2  = 25;                         % r/kt^2 at the rotor [W/(Nm)^2]
p.Kel   = p.rkt2./p.gr.^2;            % copper loss coefficients at the joints

%% Task
p.yApex = 0.5;                      % hip height at apex [m]; leg pose and
                                    % foot position are left free
p.a0 = p.q0(1);                     % thigh angle of the initial-guess pose
p.Tlb = 0.01;                       % bounds on each phase duration [s]
p.Tub = 1;
end
