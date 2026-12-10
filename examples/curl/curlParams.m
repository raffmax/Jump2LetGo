function p = curlParams()
%CURLPARAMS Parameters of the curling example (SI units: kg, m, s, N).
%   Pusher and object share the friction coefficient, so the contact force
%   is proportional to the input and the release happens at uhat = 0.
%   Both bodies start at rest at 0 and come to rest only at the final time
%   t2: the pusher at the hog line xh, the object at the target d. Release
%   time t1 and final time t2 are fixed.
%
%   The released object slides freely with the deceleration mu g and stops
%   exactly at t2, so the release speed v = mu g (t2 - t1) and the release
%   position d - mu g (t2 - t1)^2/2 are fixed by the data, and the indirect
%   solution is in closed form (CURLOPTIMUM).
%
%   The object covers v (t2 - t1)/2 after the release, the pusher (cubic
%   minimum-energy motion) needs at least v (t2 - t1)/3 to brake without
%   reversing, so d < 1.5 xh is required. With these values the optimum
%     - moves forward monotonically,
%     - still pushes at the release and brakes afterwards,
%     - keeps the pusher behind the object,
%   so no inequality constraints are needed.

p.mp = 3;      % pusher mass [kg]
p.mo = 1;      % object mass [kg]
p.mu = 0.01;   % Coulomb friction coefficient of object and pusher [-]
p.g  = 9.81;   % gravitational acceleration [m/s^2]
p.d  = 2.5;    % target position of the object [m]
p.xh = 2;      % hog line [m]: the pusher must stop there
p.t1 = 3;      % release time [s]
p.t2 = 9;      % final time [s]: both bodies at rest
end
