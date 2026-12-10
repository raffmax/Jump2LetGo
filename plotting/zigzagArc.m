function P = zigzagArc(c,r,a0,a1,n,amp,frac)
%ZIGZAGARC Torsion spring of the system sketch: arc with a zigzag in its middle part.
%   P = ZIGZAGARC(c,r,a0,a1,n,amp,frac) returns 2 x K points of an arc
%   about c = [x;y] with radius r from angle a0 to a1 (deg); the middle
%   fraction frac of the arc is a zigzag with n teeth and amplitude amp.

% angles: start, start and end of the zigzag, end
t0 = deg2rad(a0);
t1 = deg2rad(a1);
ta = t0 + (t1 - t0)*(1 - frac)/2;
tb = t1 - (t1 - t0)*(1 - frac)/2;

% plain arc (7 points), zigzag (2n - 1 points, alternating radius), plain arc
m  = 2*n;
i  = 1:m-1;
t  = [t0 + (ta - t0)*(0:6)/6, ta + (tb - ta)*i/m, tb + (t1 - tb)*(0:6)/6];
rr = [r*ones(1,7), r + amp*(2*mod(i,2) - 1), r*ones(1,7)];
P  = c(:) + rr.*[cos(t); sin(t)];
end
