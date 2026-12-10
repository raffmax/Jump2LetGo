function c = zohCurve(sol)
%ZOHCURVE Piecewise-constant input of a ZOH solution as explicit stairs.
%   c = ZOHCURVE(sol) returns [t u'], phases separated by NaN rows.

t0 = 0;                             % start time of the phase
c  = [];
for j = 1:numel(sol.T)
    U  = sol.U{j};
    N  = size(U,2);                 % number of intervals
    tj = t0 + linspace(0,sol.T(j),N+1);

    % every interval contributes its start and end time with the same input
    ts = reshape([tj(1:end-1); tj(2:end)],[],1);
    us = reshape(repmat(U,2,1),size(U,1),[]).';
    c  = [c; ts us; nan(1,1+size(U,1))]; %#ok<AGROW>
    t0 = t0 + sol.T(j);
end
c(end,:) = [];                      % no NaN row after the last phase
end
