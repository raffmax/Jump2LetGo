function [say,fid] = openLog(file)
%OPENLOG Print to the command window and to a text file at the same time.
%   [say,fid] = OPENLOG(file);
%   say('J = %.6f\n',J);      % like fprintf, written to both
%   fclose(fid);

% create the folder of the log file if needed
d = fileparts(file);
if ~isempty(d) && ~exist(d,'dir')
    mkdir(d);
end

fid = fopen(file,'w');
say = @(varargin) teePrint(fid,varargin{:});
end

function teePrint(fid,varargin)
% print to the command window and to the file
fprintf(varargin{:});
fprintf(fid,varargin{:});
end
