function sol = nlpSolve(ocp,N,scheme,variant,guess,opts)
%NLPSOLVE Direct multiphase transcription with CasADi/IPOPT.
%   sol = NLPSOLVE(ocp,N,scheme,variant,guess,opts) transcribes the
%   multiphase problem ocp with N intervals per phase and solves the NLP.
%
%   scheme : 'zoh' piecewise-constant input per interval, states by
%                  Hermite-Simpson collocation (input held over the interval)
%            'hs'  Hermite-Simpson collocation, continuous piecewise-quadratic
%                  input within each phase (separated form)
%   variant: 'shared' input-dependent events use the last input of the phase
%                     (common input): e(x,u-) = 0
%            'event'  event input: no event equality and no extra variable;
%                     only the force-sign conditions n(x,u-) >= 0 >= n(x,u+)
%                     on both one-sided limits are imposed. Since n is
%                     affine in u, an event input uhat with e(x,uhat) = 0
%                     exists; it is reconstructed after the solve (see sol.uh)
%   Each phase has its own input nodes (first jump always representable).
%   Cost: sum_j int l_j(x,u) dt (Lagrange form, Simpson quadrature), with
%   l_j = ocp.L{j} if given, else 1/2 u'u.
%
%   ocp fields: P, nx(j), nu, f{j}(x,u), reset{j}(x) (j<P),
%     ev{j}.type 'state'|'input', ev{j}.fun (e(x) or e(x,u)),
%     ev{j}.efull (optional, input events: uhat is reconstructed from
%         efull(x,uhat) = 0, e.g. the full contact force, instead of by
%         interpolation; efull must be affine in u),
%     ev{j}.adm (normal force n(x,u) of the force-sign conditions),
%     h(T,X0,XT) -> MX,
%     path{j} (optional c(x,u) >= 0 at nodes and midpoints),
%     hineq(T,X0,XT) >= 0 (optional), Tlb, Tub,
%     L{j} (optional running cost l(x,u), default 1/2 u'u).
%   guess: struct with T, and function handles x{j}(s), u{j}(s), s in [0,1]
%     (a field uh is ignored).
%   opts: tol (1e-8, IPOPT's default, see STUDYTOL), print (0),
%     maxIter (3000), nRuns (1): the NLP is built once and solved nRuns
%     times from the same initial guess; sol.time is the mean IPOPT wall
%     time, sol.times all of them.
%     ipopt (struct, optional): further IPOPT options; they are added to,
%     or override, the defaults set here (e.g. mu_strategy).
%
%   sol fields: T, X{j}, U{j}, UM{j} (midpoint inputs, 'hs' only), uL{j},
%     uR{j} (first and last input of the phase), uh{j} (event input or []:
%     'event': solution of efull(x,uhat) = 0 if efull is given, else the
%     interpolation on [u-,u+] with n(x,uhat) = 0), uhInterp{j} (always the
%     interpolation), lamPM{j} ([n(x,u-) n(x,u+)], 'event'),
%     J (cost), ok, status, iter, iterSame, time, times, N, scheme, variant.

import casadi.*

%% Options
if nargin < 6
    opts = struct();
end
opts = withDefault(opts,'tol',1e-8);
opts = withDefault(opts,'print',0);
opts = withDefault(opts,'maxIter',3000);
opts = withDefault(opts,'nRuns',1);
opts = withDefault(opts,'ipopt',struct());

isZoh = strcmp(scheme,'zoh');
P  = ocp.P;     % number of phases
nu = ocp.nu;    % input dimension

%% Decision variables, dynamics and cost of each phase
opti = Opti();
T  = opti.variable(P);   % phase durations
X  = cell(1,P);          % states at the nodes
XM = cell(1,P);          % states at the interval midpoints
U  = cell(1,P);          % inputs: one per interval (zoh) or per node (hs)
UM = cell(1,P);          % inputs at the midpoints (hs only)
uL = cell(1,P);          % first input of the phase
uR = cell(1,P);          % last input of the phase
lamM = cell(1,P);        % normal force with u- and u+ at the event ('event')
lamP = cell(1,P);
J  = 0;                 % cost: input energy of all phases

for j = 1:P
    nx = ocp.nx(j);
    X{j}  = opti.variable(nx,N+1);
    XM{j} = opti.variable(nx,N);
    h = T(j)/N;          % interval length
    if isZoh
        U{j} = opti.variable(nu,N);
    else
        U{j}  = opti.variable(nu,N+1);
        UM{j} = opti.variable(nu,N);
    end

    % intervals: input at start (ua), midpoint (um) and end (ub),
    % Simpson quadrature of the cost, Hermite-Simpson defects
    costFun = optionalCell(ocp,'L',j);   % running cost l(x,u), default 1/2 u'u
    for k = 1:N
        if isZoh
            ua = U{j}(:,k);
            um = ua;
            ub = ua;
        else
            ua = U{j}(:,k);
            um = UM{j}(:,k);
            ub = U{j}(:,k+1);
        end
        if isempty(costFun)
            if isZoh
                J = J + h*0.5*sumsqr(ua);
            else
                J = J + h/6*0.5*(sumsqr(ua) + 4*sumsqr(um) + sumsqr(ub));
            end
        else
            J = J + h/6*(costFun(X{j}(:,k),ua) + 4*costFun(XM{j}(:,k),um) ...
                         + costFun(X{j}(:,k+1),ub));
        end
        fa = ocp.f{j}(X{j}(:,k),ua);
        fb = ocp.f{j}(X{j}(:,k+1),ub);
        fm = ocp.f{j}(XM{j}(:,k),um);
        opti.subject_to(XM{j}(:,k) == 0.5*(X{j}(:,k)+X{j}(:,k+1)) + h/8*(fa-fb));   % midpoint state
        opti.subject_to(X{j}(:,k+1) == X{j}(:,k) + h/6*(fa + 4*fm + fb));           % Simpson step
    end

    % one-sided limits of the input at the phase boundaries
    uL{j} = U{j}(:,1);
    uR{j} = U{j}(:,end);

    % path constraints at all nodes (input: the one active on the right of
    % the node; the last node uses the last input of the phase) and at
    % the midpoints
    pathFun = optionalCell(ocp,'path',j);
    if ~isempty(pathFun)
        for k = 1:N+1
            uk = U{j}(:,min(k,size(U{j},2)));
            opti.subject_to(pathFun(X{j}(:,k),uk) >= 0);
        end
        for k = 1:N
            if isZoh
                um = U{j}(:,k);
            else
                um = UM{j}(:,k);
            end
            opti.subject_to(pathFun(XM{j}(:,k),um) >= 0);
        end
    end

    % bounds on the phase duration
    opti.subject_to(T(j) >= ocp.Tlb(j));
    opti.subject_to(T(j) <= ocp.Tub(j));
end

%% Transitions between the phases
for j = 1:P-1
    xT = X{j}(:,end);                                   % state at the event
    opti.subject_to(X{j+1}(:,1) == ocp.reset{j}(xT));   % reset map
    ev = ocp.ev{j};

    if strcmp(ev.type,'state')
        % state-only event, e.g. touchdown
        opti.subject_to(ev.fun(xT) == 0);
        continue
    end

    % input-dependent event, e.g. detachment
    if strcmp(variant,'shared')
        % common input: evaluated with the last input of the phase
        opti.subject_to(ev.fun(xT,uR{j}) == 0);
    else
        % event input: no event equality, force-sign conditions only;
        % uhat is reconstructed after the solve
        opti.subject_to(ev.adm(xT,uR{j}) >= 0);         % pushes until detachment
        lamM{j} = ev.adm(xT,uR{j});
        lamP{j} = ev.adm(xT,uL{j+1});
    end
    opti.subject_to(ev.adm(xT,uL{j+1}) <= 0);           % separates afterwards
end

%% Boundary conditions
X0 = cellfun(@(x) x(:,1),X,'UniformOutput',false);     % initial state of each phase
XT = cellfun(@(x) x(:,end),X,'UniformOutput',false);   % final state of each phase
opti.subject_to(ocp.h(T,X0,XT) == 0);
if isfield(ocp,'hineq')
    opti.subject_to(ocp.hineq(T,X0,XT) >= 0);
end

%% Cost
opti.minimize(J);

%% Solve (nRuns times from the same initial guess)
ipoptOpts = struct('tol',opts.tol,'acceptable_tol',opts.tol,'max_iter',opts.maxIter, ...
    'print_level',opts.print,'mu_strategy','adaptive','linear_solver','mumps');
extra = fieldnames(opts.ipopt);
for i = 1:numel(extra)
    ipoptOpts.(extra{i}) = opts.ipopt.(extra{i});   % additional / overriding options
end
opti.solver('ipopt',struct('print_time',false,'record_time',true),ipoptOpts);

s  = linspace(0,1,N+1);             % normalized time of the nodes
sm = (s(1:end-1)+s(2:end))/2;       % and of the midpoints
times = nan(1,opts.nRuns);
iters = nan(1,opts.nRuns);
okAll = true;
for run = 1:opts.nRuns
    % initial guess (set again before every run, so all runs start alike)
    opti.set_initial(T,guess.T);
    for j = 1:P
        opti.set_initial(X{j},guess.x{j}(s));
        opti.set_initial(XM{j},guess.x{j}(sm));
        if isZoh
            opti.set_initial(U{j},guess.u{j}(sm));
        else
            opti.set_initial(U{j},guess.u{j}(s));
            opti.set_initial(UM{j},guess.u{j}(sm));
        end
    end

    try
        r  = opti.solve();
        ok = true;
    catch
        r  = opti.debug;            % last iterate of a failed solve
        ok = false;
    end
    st = opti.stats();
    okAll = okAll && ok && strcmp(st.return_status,'Solve_Succeeded');
    iters(run) = st.iter_count;
    if isfield(st,'t_wall_total')
        times(run) = st.t_wall_total;
    elseif isfield(st,'t_wall_solver')
        times(run) = st.t_wall_solver;
    end
end

%% Solution
sol.ok       = okAll;
sol.status   = st.return_status;
sol.iter     = st.iter_count;
sol.iterSame = all(iters == iters(1));        % runs are deterministic: same iterations
sol.time     = mean(times);
sol.times    = times;
sol.J        = r.value(J);
sol.T       = r.value(T).';
for j = 1:P
    sol.X{j} = r.value(X{j});
    sol.U{j} = r.value(U{j});
    if ~isempty(UM{j})
        sol.UM{j} = r.value(UM{j});
    end
    sol.uL{j} = r.value(uL{j});
    sol.uR{j} = r.value(uR{j});
    sol.uh{j}       = [];
    sol.uhInterp{j} = [];
    sol.lamPM{j}    = [];
    if ~isempty(lamM{j})
        % event input, reconstructed from the converged detachment state:
        % interpolation on the segment [u-,u+] with n(x,uhat) = 0 ...
        lm = r.value(lamM{j});
        lp = r.value(lamP{j});
        um = r.value(uR{j});
        up = r.value(uL{j+1});
        sol.uhInterp{j} = (lm*up - lp*um)/(lm - lp);
        sol.lamPM{j}    = [lm lp];
        sol.uh{j}       = sol.uhInterp{j};
        % ... or, if given, from efull(x,uhat) = 0 (affine in uhat, e.g.
        % the full contact force): uhat = -B^+ a
        if isfield(ocp.ev{j},'efull')
            xT = r.value(X{j}(:,end));
            a  = full(ocp.ev{j}.efull(xT,zeros(nu,1)));
            B  = zeros(numel(a),nu);
            for c = 1:nu
                ec = zeros(nu,1);
                ec(c) = 1;
                B(:,c) = full(ocp.ev{j}.efull(xT,ec)) - a;
            end
            sol.uh{j} = -pinv(B)*a;
        end
    end
end
sol.N       = N;
sol.scheme  = scheme;
sol.variant = variant;
end

%% ------------------------------------------------------------------------
function s = sumsqr(v)
% sum of squares (also for CasADi expressions)
s = sum(v.^2);
end

function opts = withDefault(opts,name,value)
% set opts.(name) = value unless it is given
if ~isfield(opts,name)
    opts.(name) = value;
end
end

function c = optionalCell(s,name,j)
% s.(name){j} if this entry exists, [] otherwise
c = [];
if isfield(s,name) && numel(s.(name)) >= j
    c = s.(name){j};
end
end
