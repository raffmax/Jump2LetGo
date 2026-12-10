function exportFigures(C,H,NsC,NsH,figDir)
%EXPORTFIGURES Write the data of Figs. 2 and 3 for pgfplots.
%   EXPORTFIGURES(C,H,NsC,NsH,figDir) writes plain-text tables (*.dat,
%   whitespace separated, one header row, 'nan' rows separate line
%   segments) to
%       figDir/trajectories_data/   (Fig. 2), one file per curve
%       figDir/convergence_data/    (Fig. 3)
%   The curves of Fig. 2 come from FIG2DATACURL / FIG2DATAHOP, the same
%   functions that curling.m / hopper.m plot in MATLAB. Event times and
%   axis limits are hard-coded in Figures/*.tex; the event times are
%   printed here to check them.

%% Fig. 2: trajectories, <example>_<group>_<curve>.dat
d  = prep(fullfile(figDir,'trajectories_data'));
Dc = fig2DataCurl(C);
Dh = fig2DataHop(H);
writeGroup(d,'curl_u',Dc.u,{'t','u'});
writeGroup(d,'curl_x',Dc.x,{'t','x'});
writeGroup(d,'hop_u',Dh.u,{'t','u1','u2'});
writeGroup(d,'hop_lam',rmfield(Dh.lam,'jump'),{'t','lt','ln'});
writeDat(fullfile(d,'hop_lam_jump.dat'),{'t','ln'},Dh.lam.jump);
fprintf(['Fig. 2 event times: curling tau %.4g, t2 %.4g, rest %.4g; ' ...
    'hopper touch-down %.4g, lift-off %.4g, end %.4g\n'], ...
    Dc.tau,Dc.tEnd,Dc.tRest,Dh.tTD,Dh.tLO,Dh.tEnd);

%% Fig. 3: convergence, errors of the four transcriptions versus N
d    = prep(fullfile(figDir,'convergence_data'));
Nmin = 5;                                   % plotted meshes: N >= Nmin per phase
tr   = {'zoh','shared'; 'zoh','event'; 'hs','shared'; 'hs','event'};
hdr  = {'zohShared','zohEvent','hsShared','hsEvent'};
plots = {'curl_cost', C.R, NsC, 'err'
         'hop_cost',  H.R, NsH, 'err'};
for e = 1:size(plots,1)
    [name,R,Ns,fld] = plots{e,:};
    keep = Ns(:) >= Nmin;
    M = Ns(keep);
    M = M(:);
    for k = 1:4
        Rk  = R.(tr{k,1}).(tr{k,2});
        err = Rk.(fld)(keep);
        err(err < 1e-13) = 1e-15;  % exact up to round-off: drawn at the floor; NaN: not computed
        err(Rk.ok(keep) ~= 1) = NaN;   % failed solves (e.g. infeasible on very coarse meshes) are not drawn
        M = [M err(:)]; %#ok<AGROW>
    end
    writeDat(fullfile(d,[name '.dat']),[{'N'} hdr],M);
end

% hopper IPOPT iterations to convergence versus N (one solve per mesh, Fig. 3c),
% columns N i<name>; failed solves are not drawn
keep = NsH(:) >= Nmin;
M = NsH(keep);
M = M(:);
for k = 1:4
    R  = H.R.(tr{k,1}).(tr{k,2});
    it = R.iter(keep);
    it(R.ok(keep) ~= 1) = NaN;
    M = [M it(:)]; %#ok<AGROW>
end
writeDat(fullfile(d,'hop_iter.dat'),[{'N'} strcat('i',hdr)],M);
fprintf('figure data written to %s\n',figDir);
end

%% helpers
function d = prep(d)
% create the data folder and remove stale tables
if ~exist(d,'dir')
    mkdir(d);
end
delete(fullfile(d,'*'));
end

function writeGroup(d,prefix,S,hdr)
% one table prefix_<field>.dat per field of S
for f = fieldnames(S).'
    writeDat(fullfile(d,[prefix '_' f{1} '.dat']),hdr,S.(f{1}));
end
end

function writeDat(file,hdr,M)
% header row hdr, then the rows of M ('nan' for NaN)
fid = fopen(file,'w');
fprintf(fid,'%s\n',strjoin(hdr,' '));
txt = sprintf([repmat('%.10g ',1,size(M,2)-1) '%.10g\n'],M.');
fprintf(fid,'%s',strrep(txt,'NaN','nan'));
fclose(fid);
end
