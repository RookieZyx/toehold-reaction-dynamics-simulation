function D = load_kinetics_data(system, kind)
%LOAD_KINETICS_DATA  Read a fluorescence time course from data/.
%
%   D = load_kinetics_data(system)                 % experimental data
%   D = load_kinetics_data(system, 'simulated')    % published simulated curves
%
%   system : 'nonS' (p-AAC, Figure 1B) or 'S' (AAC with H3+, Figure 1D)
%   D.t    : time (min), column vector
%   D.T0   : trigger concentrations (nM) of the columns of D.F
%   D.F    : fluorescence change F - F0 (a.u.), one column per T0

if nargin < 2 || isempty(kind)
    kind = 'experimental';
end
switch lower(kind)
    case {'experimental', 'exp'}
        suffix = 'experimental';
    case {'simulated', 'sim'}
        suffix = 'simulated_published';
    otherwise
        error('load_kinetics_data:kind', 'Unknown kind "%s".', kind);
end

root = fileparts(fileparts(mfilename('fullpath')));
file = fullfile(root, 'data', sprintf('%s_%s.csv', system, suffix));
if ~exist(file, 'file')
    error('load_kinetics_data:file', 'Data file not found: %s', file);
end
M = dlmread(file, ',', 1, 0);   % skip header; works in MATLAB and Octave

D.t  = M(:, 1);
D.T0 = [25 10 5 1 0.5 0];
D.F  = M(:, 2:7);
D.file = file;
end
