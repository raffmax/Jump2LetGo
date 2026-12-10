function S = saveResults(file,varargin)
%SAVERESULTS Merge study results into a .mat file.
%   S = SAVERESULTS(file,'C',C,'NsC',NsC) loads file (if it exists), sets or
%   overwrites the given variables and saves it again. So the curling study
%   (C, NsC) and the hopper study (H, NsH) can be recomputed separately.
%   Returns all variables now stored in the file.

% create the folder of the file if needed
d = fileparts(file);
if ~isempty(d) && ~exist(d,'dir')
    mkdir(d);
end

% variables already stored
S = struct();
if exist(file,'file')
    S = load(file);
end

% set or overwrite the given name-value pairs
for k = 1:2:numel(varargin)
    S.(varargin{k}) = varargin{k+1};
end
save(file,'-struct','S');
end
