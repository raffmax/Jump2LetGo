function [x,y] = hatchLines(x0,y0,dx,dy,n,step,dir)
%HATCHLINES Short parallel strokes for hatched ground and walls.
%   [x,y] = HATCHLINES(x0,y0,dx,dy,n,step,dir) returns n strokes from
%   (x0,y0) + (k-1)*step*dir to that point + (dx,dy), k = 1..n, as one
%   NaN-separated polyline (plot it with a single LINE call).

% start points of the strokes
k  = (0:n-1).';
xs = x0 + k*step*dir(1);
ys = y0 + k*step*dir(2);

% one row [start, end, NaN] per stroke, strung together
x = [xs, xs + dx, nan(n,1)].';
y = [ys, ys + dy, nan(n,1)].';
x = x(:);
y = y(:);
end
