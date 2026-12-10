function S = figmaStyle()
%FIGMASTYLE Colors and stroke widths of the system sketch (Figma).
%   Taken from the Figma system sketch. Stroke widths are in Figma px
%   (1 px = 1 bp at column width); the animations scale them with the
%   drawing (see the line-width function lw in ANIMATECURL, ANIMATEHOP).

% colors
S.ink  = [26 26 26]/255;      % outlines, ground, hog line
S.link  = [60 66 71]/255;      % leg links
S.grey  = [179 179 179]/255;   % bodies (pusher, carriage)
S.light = [220 220 220]/255;   % second body (object)

% stroke widths [Figma px]
S.w.outline = 0.6;            % body outline
S.w.ground  = 0.8;             % ground and guide lines
S.w.hatch   = 0.35;            % hatching
S.w.link    = 2.4;             % leg links
S.w.spring  = 0.45;            % torsion springs
S.w.hog     = 0.9;             % hog line
S.w.target  = 0.6;             % target line (dashed)
end
