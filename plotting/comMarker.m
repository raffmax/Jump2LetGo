function g = comMarker(ax,r,ink,lw)
%COMMARKER Center-of-mass marker of the system sketch (quartered disc) at the origin.
%   g = COMMARKER(ax,r,ink,lw) returns an hgtransform; move it with
%   g.Matrix = makehgtform('translate',[x y 0]).
g = hgtransform('Parent',ax);
t = linspace(0,pi/2,24);
rectangle('Parent',g,'Position',[-r -r 2*r 2*r],'Curvature',[1 1], ...
    'FaceColor','w','EdgeColor',ink,'LineWidth',lw);
patch('Parent',g,'XData',[0 r*cos(t)],'YData',[0 r*sin(t)], ...
    'FaceColor',ink,'EdgeColor','none');                 % upper right quarter
patch('Parent',g,'XData',[0 -r*cos(t)],'YData',[0 -r*sin(t)], ...
    'FaceColor',ink,'EdgeColor','none');                 % lower left quarter
end
