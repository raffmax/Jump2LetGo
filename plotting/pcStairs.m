function h = pcStairs(ax,c,col,lw)
%PCSTAIRS Draw a piecewise-constant (PC) input as stairs.
%   h = PCSTAIRS(ax,c,col,lw) with c = [t u] from ZOHCURVE (two rows per
%   interval, NaN rows between phases): solid horizontal segments, and the
%   jumps between them as thin dotted connectors. Returns the handle of
%   the solid line (for legends).

% solid: one segment per interval (NaN after every second row)
n  = size(c,1);
cs = nan(n + floor(n/2),2);
k  = 0;
i  = 1;
while i < n
    if any(isnan(c(i,:)))            % phase separator: skip
        i = i + 1;
        continue
    end
    cs(k+(1:2),:) = c(i:i+1,:);
    k = k + 3;                       % leaves a NaN row
    i = i + 2;
end
h = plot(ax,cs(:,1),cs(:,2),'-','Color',col,'LineWidth',lw);

% thin connectors (the full stairs, incl. the vertical jumps)
plot(ax,c(:,1),c(:,2),':','Color',col,'LineWidth',0.5,'HandleVisibility','off');
end
