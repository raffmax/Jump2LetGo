function e = inputError(sol,ref)
%INPUTERROR Relative L2 error of the input curve of a direct solution.
%   e = ||u_N - u*||_L2 / ||u*||_L2 over all phases. Each phase is compared
%   in normalized time s = t/T_j and weighted with the reference duration,
%   so that slightly different durations do not show up as input errors.

s   = linspace(0,1,4001);
num = 0;                           % ||u_N - u*||^2
den = 0;                           % ||u*||^2
for j = 1:numel(ref.T)
    ur  = inputCurve(ref,j,s);
    d   = inputCurve(sol,j,s) - ur;
    num = num + ref.T(j)*trapz(s,sum(d.^2,1));
    den = den + ref.T(j)*trapz(s,sum(ur.^2,1));
end
e = sqrt(num/den);
end
