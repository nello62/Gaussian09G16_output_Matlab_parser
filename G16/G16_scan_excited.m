function sc = G16_scan_excited(files, atoms, varargin)
% G16_SCAN_EXCITED  Reads TD-DFT excited states along a scan of a coordinate.
%
%   sc = G16_SCAN_EXCITED(files, atoms)
%   sc = G16_SCAN_EXCITED(files, atoms, 'Name', Value, ...)
%
%   PHASE 1 OF 2 (reading). Reads a series of Gaussian 09/16 output files,
%   one per point of a scan, each containing a TD-DFT calculation (e.g.
%   Opt=ModRedundant followed by --Link1-- TD=(NStates=N) Geom=AllCheck).
%   For every file it measures the coordinate defined by ATOMS on the last
%   geometry, takes the last SCF energy (ground state, S0) and ALL the
%   excited states found (energy, wavelength, oscillator strength, label).
%   The struct is returned (and optionally saved to a .mat file);
%   G16_PLOT_SCAN_EXCITED draws it, choosing the states, the units and the
%   style, without reading the output files again.
%
%   INPUT
%     files   - wildcard pattern ('scan_CNNC_*.log'), folder name, or cell
%               array of file names
%     atoms   - atom indices defining the coordinate:
%                 [i j] distance (Angstrom), [i j k] angle, [i j k l] dihedral
%
%   OPTIONAL NAME-VALUE PAIRS
%     'MaxStates'  maximum number of excited states stored (default: all)
%     'Absolute'   true (default): dihedral as |phi| in 0..180
%     'Sort'       'none' (default, file-name order) | 'ascend' | 'descend'
%     'SaveAs'     .mat file where the struct is saved (variable 'sc')
%     'Verbose'    true (default) | false  print a table of S1 and S2
%     'plot'       false (default) | true  shortcut for
%                  G16_plot_scan_excited(sc) with default settings
%
%   OUTPUT  struct sc with fields:
%     .coord       [N x 1]  coordinate (Angstrom or degrees)
%     .coordType   'distance' | 'angle' | 'dihedral'
%     .coordLabel  default axis label
%     .atoms       atom indices used
%     .E_SCF       [N x 1]  ground-state SCF energy (Hartree)
%     .method      {N x 1}  ground-state method, e.g. 'RB3LYP'
%     .nstates     number of state columns stored (K)
%     .eV          [N x K]  excitation energies (eV), NaN if state missing
%     .nm          [N x K]  excitation wavelengths (nm)
%     .f           [N x K]  oscillator strengths
%     .label       {N x K}  state labels from Gaussian ('Singlet-BU', ...)
%     .files       {N x 1}
%     .created     date and time of the reading
%
%   EXAMPLES
%     % 1) read once and save
%     sc = G16_scan_excited('scan_CNNC_*.log', [4 7 8 9], ...
%                           'Sort', 'descend', 'SaveAs', 'scan_CNNC_td.mat');
%
%     % 2) plot from the struct or from the .mat file
%     G16_plot_scan_excited(sc, 'Shade', [60 120], ...
%                           'XLabel', 'dihedral (CNNC)/deg');
%     G16_plot_scan_excited('scan_CNNC_td.mat', 'States', 1:3, ...
%                           'Mode', 'excitation', 'SaveAs', 'scan_exc.pdf');
%
%   NOTES
%     - The excitation energies are vertical, computed at the geometry
%       optimized for the ground state (constrained).
%     - States are stored by index (S1, S2, ...), not by character: where
%       two states cross, a curve changes character. Check .label and the
%       orbital contributions (G16_tddft) near crossings.
%     - Where the closed-shell reference is unstable (Stable keyword), the
%       TD-DFT energies are unreliable.
%
%   See also: G16_PLOT_SCAN_EXCITED, G16_SCAN_PROFILE, G16_TDDFT
%
%   Author: Sebastiano Trusso, CNR - Istituto per i Processi Chimico-Fisici (IPCF), Messina, Italy
%   Email: sebastiano.trusso@cnr.it
%   Developed with the assistance of an AI coding tool (Claude, Anthropic), under the author's supervision and review.

% -------------------------------------------------------------------------
% Parse input arguments
% -------------------------------------------------------------------------
p = inputParser;
addRequired(p,  'files', @(x) ischar(x) || isstring(x) || iscell(x));
addRequired(p,  'atoms', @(x) isnumeric(x) && any(numel(x) == [2 3 4]));
addParameter(p, 'MaxStates', Inf,   @(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p, 'Absolute',  true,  @(x) islogical(x) || isnumeric(x));
addParameter(p, 'Sort',      'none', @ischar);
addParameter(p, 'SaveAs',    '',    @(x) ischar(x) || isstring(x));
addParameter(p, 'Verbose',   true,  @(x) islogical(x) || isnumeric(x));
addParameter(p, 'plot',      false, @(x) islogical(x) || isnumeric(x));
parse(p, files, atoms, varargin{:});
opt   = p.Results;
atoms = atoms(:).';

flist = file_list(files);
N = numel(flist);
if N == 0, error('G16_scan_excited: no files found.'); end

types = {'', 'distance', 'angle', 'dihedral'};
ctype = types{numel(atoms)};

% -------------------------------------------------------------------------
% Read each file
% -------------------------------------------------------------------------
coord  = nan(N, 1);
E      = nan(N, 1);
method = cell(N, 1);
TD     = cell(N, 1);
for k = 1:N
    fn = flist{k};
    if ~isfile(fn), error('G16_scan_excited: file not found: %s', fn); end
    fid = fopen(fn, 'r');  raw = fread(fid, '*char')';  fclose(fid);
    lines = strsplit(raw, newline);
    if isempty(strfind(raw, 'Normal termination'))                 %#ok<STREMP>
        warning('G16_scan_excited:termination', ...
                '%s: no "Normal termination" found.', fn);
    end

    mol = G16_structure(fn, 'Lines', lines);
    evalc('en = G16_energy(fn, ''Lines'', lines);');
    evalc('td = G16_tddft(fn);');

    X = mol.xyz(atoms, :);
    switch ctype
        case 'distance', coord(k) = norm(X(1,:) - X(2,:));
        case 'angle',    coord(k) = bond_angle(X(1,:), X(2,:), X(3,:));
        case 'dihedral'
            phi = dihedral_angle(X(1,:), X(2,:), X(3,:), X(4,:));
            if opt.Absolute, phi = abs(phi); end
            coord(k) = phi;
    end
    E(k)      = en.SCF;
    method{k} = en.method;
    if ~isfield(td, 'Nstates') || td.Nstates == 0
        warning('G16_scan_excited:noTD', '%s: no excited states found.', fn);
    end
    TD{k} = td;
end

% -------------------------------------------------------------------------
% Pack the states into N x K arrays (state index = column)
% -------------------------------------------------------------------------
K = 0;
for k = 1:N
    if isfield(TD{k}, 'n') && ~isempty(TD{k}.n), K = max(K, max(TD{k}.n)); end
end
K = min(K, opt.MaxStates);
eV  = nan(N, K);  nm = nan(N, K);  f = nan(N, K);  lab = repmat({''}, N, K);
for k = 1:N
    td = TD{k};
    if ~isfield(td, 'n'), continue; end
    for i = 1:numel(td.n)
        s = td.n(i);
        if s <= K
            eV(k, s) = td.eV(i);  nm(k, s) = td.nm(i);
            f(k, s)  = td.f(i);   lab{k, s} = td.mult{i};
        end
    end
end

% -------------------------------------------------------------------------
% Sort
% -------------------------------------------------------------------------
switch lower(opt.Sort)
    case 'descend', [~, idx] = sort(coord, 'descend');
    case 'ascend',  [~, idx] = sort(coord, 'ascend');
    case 'none',    idx = (1:N).';
    otherwise, error('G16_scan_excited: Sort must be ascend, descend or none.');
end
switch ctype
    case 'distance', clab = sprintf('d(%d-%d) / A', atoms);
    case 'angle',    clab = sprintf('angle(%d-%d-%d) / deg', atoms);
    case 'dihedral', clab = sprintf('dihedral(%d-%d-%d-%d) / deg', atoms);
end

sc.coord      = coord(idx);
sc.coordType  = ctype;
sc.coordLabel = clab;
sc.atoms      = atoms;
sc.absolute   = logical(opt.Absolute);
sc.E_SCF      = E(idx);
sc.method     = method(idx);
sc.nstates    = K;
sc.eV         = eV(idx, :);
sc.nm         = nm(idx, :);
sc.f          = f(idx, :);
sc.label      = lab(idx, :);
sc.files      = flist(idx);
sc.created    = datestr(now, 'yyyy-mm-dd HH:MM:SS');

% -------------------------------------------------------------------------
% Print (S1 and S2)
% -------------------------------------------------------------------------
if opt.Verbose
    show = 1:min(2, K);
    dE = (sc.E_SCF - min(sc.E_SCF)) * 27.211386;
    fprintf('\n%-20s %10s %10s', 'file', 'coord', 'S0 (eV)');
    for j = show, fprintf('   %-26s', sprintf('S%d: eV / f / label', j)); end
    fprintf('\n');
    for k = 1:N
        [~, nmf, ex] = fileparts(sc.files{k});
        fprintf('%-20s %10.2f %10.3f', [nmf ex], sc.coord(k), dE(k));
        for j = show
            fprintf('   %6.3f %6.4f %-12s', sc.eV(k, j), sc.f(k, j), sc.label{k, j});
        end
        fprintf('\n');
    end
    fprintf('(%d excited states stored per point)\n\n', K);
end

% -------------------------------------------------------------------------
% Save and (optionally) plot
% -------------------------------------------------------------------------
if ~isempty(opt.SaveAs)
    if exist('OCTAVE_VERSION', 'builtin')
        save('-v7', char(opt.SaveAs), 'sc');
    else
        save(char(opt.SaveAs), 'sc');
    end
    if opt.Verbose, fprintf('Saved to %s (variable ''sc'')\n\n', char(opt.SaveAs)); end
end
if opt.plot
    G16_plot_scan_excited(sc);
end
end

% =========================================================================
% Local functions
% =========================================================================
function flist = file_list(files)
if isstring(files), files = char(files); end
if iscell(files), flist = files(:); return; end
if isfolder(files)
    d = [dir(fullfile(files, '*.log')); dir(fullfile(files, '*.out'))];
else
    d = dir(files);
end
d = d(~[d.isdir]);
flist = cellfun(@(f, n) fullfile(f, n), {d.folder}, {d.name}, 'UniformOutput', false);
flist = flist(:);
end

function a = bond_angle(p1, p2, p3)
u = p1 - p2;  v = p3 - p2;
a = atan2d(norm(cross(u, v)), dot(u, v));
end

function phi = dihedral_angle(p1, p2, p3, p4)
b1 = p2 - p1;  b2 = p3 - p2;  b3 = p4 - p3;
n1 = cross(b1, b2);  n2 = cross(b2, b3);
phi = atan2d(dot(cross(n1, n2), b2 / norm(b2)), dot(n1, n2));
end
