function scan = G16_scan_profile(files, atoms, varargin)
% G16_SCAN_PROFILE  Reads a scan: geometric coordinate, SCF energy and <S^2>.
%
%   scan = G16_SCAN_PROFILE(files, atoms)
%   scan = G16_SCAN_PROFILE(files, atoms, 'Name', Value, ...)
%
%   PHASE 1 OF 2 (reading). Reads a series of Gaussian 09/16 output files,
%   one per point of a relaxed/constrained scan; on the LAST geometry of each
%   file measures the internal coordinate defined by ATOMS, and takes the
%   LAST SCF energy and <S^2>. The result is returned (and optionally saved
%   to a .mat file) as a struct that G16_PLOT_SCAN_PROFILE turns into a
%   figure: the figure can then be changed as often as needed without
%   reading the output files again.
%
%   INPUT
%     files   - one of:
%                 * a wildcard pattern, e.g. 'scan_CNNC_*.log'
%                 * a folder name (all *.log and *.out files in it)
%                 * a cell array of file names
%     atoms   - atom indices (Gaussian numbering, 1-based) of the coordinate:
%                 [i j]       bond length  i-j          (Angstrom)
%                 [i j k]     bond angle   i-j-k        (degrees)
%                 [i j k l]   dihedral     i-j-k-l      (degrees)
%
%   OPTIONAL NAME-VALUE PAIRS
%     'Overlay'    additional series computed at (some of) the same points,
%                  e.g. broken-symmetry unrestricted energies: a pattern or
%                  folder (one series), or a cell array of patterns/folders
%                  (one series each). The same atoms are used.
%     'OverlayLabels'  cell array of labels for the overlay series
%                  (default: method and folder name, e.g. 'UB3LYP (uopt)')
%     'Units'      units of the relative energies .dE stored in the struct
%                  (the plot can use different units):
%                  'kJ/mol' (default) | 'kcal/mol' | 'eV' | 'cm-1' | 'Hartree'
%     'Reference'  zero of the relative energy: 'min' (default, lowest point
%                  of the main series) | 'first' | 'last' | point index |
%                  {'Hartree', E0}
%     'Absolute'   true (default): dihedral as |phi| in 0..180;
%                  false: signed dihedral in -180..180
%     'Sort'       'none' (default, file-name order) | 'ascend' | 'descend'
%                  (by the coordinate). Keep 'none' when several coordinates
%                  of the same scan must be compared point by point.
%     'SaveAs'     .mat file where the struct is saved (variable 'scan')
%     'Verbose'    true (default) | false   print the table
%     'plot'       false (default) | true   shortcut for
%                  G16_plot_scan_profile(scan) with default settings
%
%   OUTPUT  struct scan with fields:
%     .coord       [N x 1] coordinate value (Angstrom or degrees)
%     .coordType   'distance' | 'angle' | 'dihedral'
%     .coordLabel  default axis label, e.g. 'dihedral(4-7-8-9) / deg'
%     .atoms       atom indices used
%     .E_SCF       [N x 1] SCF energy (Hartree)
%     .E_ref       reference energy (Hartree) used for .dE
%     .dE          [N x 1] relative energy in .units
%     .units       char, units of .dE
%     .S2          [N x 1] <S^2> before annihilation (0 for restricted
%                  closed-shell jobs, NaN if not available)
%     .method      {N x 1} method string, e.g. 'RB3LYP'
%     .files       {N x 1} file names
%     .iMin, .iMax index of the minimum and maximum energy point
%     .overlay     struct array, one element per overlay series, with fields
%                  coord, E_SCF, dE, S2, method, files, label
%     .created     date and time of the reading
%     .table       MATLAB table with the main series (if table() exists)
%
%   EXAMPLES
%     % 1) read once and save
%     scan = G16_scan_profile('scan_CNNC_*.log', [4 7 8 9], ...
%            'Units', 'kcal/mol', 'Reference', 'first', 'Sort', 'descend', ...
%            'Overlay', {'stability/stab_*.log', 'uopt/uopt_*.log'}, ...
%            'OverlayLabels', {'UB3LYP, scan geometry', 'UB3LYP, reoptimized'}, ...
%            'SaveAs', 'scan_CNNC.mat');
%
%     % 2) plot, as many times as needed, from the struct or the .mat file
%     G16_plot_scan_profile(scan, 'XLabel', 'dihedral (CNNC)/deg');
%     G16_plot_scan_profile('scan_CNNC.mat', 'Units', 'kJ/mol', ...
%                           'Shade', [60 120], 'SaveAs', 'scan.pdf');
%
%     % N=N bond length and CNN angle along the same scan
%     d   = G16_scan_profile('scan_CNNC_*.log', [7 8],   'Verbose', false);
%     cnn = G16_scan_profile('scan_CNNC_*.log', [4 7 8], 'Verbose', false);
%
%   NOTES
%     - The last geometry and the last "SCF Done" of each file are used.
%       For Opt + --Link1-- TD jobs (Geom=AllCheck, Guess=Read) the second
%       job reads the optimized geometry, so both coincide with those of
%       the optimization. For jobs with several optimizations in one file
%       (e.g. Opt=ModRedundant with a scan "S" keyword) split the file or
%       use G16_structure/G16_energy with the 'step' option.
%     - Files that did not terminate normally are flagged with a warning
%       and kept in the output: check them before using the energy.
%     - The SCF energy is the electronic energy at the computed geometry;
%       no zero-point or thermal corrections are included.
%     - For Stable=Opt jobs the last "SCF Done" is that of the stable
%       (e.g. broken-symmetry unrestricted) solution. <S^2> close to 1
%       indicates a singlet diradical contaminated by the triplet: the
%       energy is then only qualitative.
%
%   See also: G16_PLOT_SCAN_PROFILE, G16_SCAN_EXCITED, G16_STRUCTURE, G16_ENERGY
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
addParameter(p, 'Overlay',       {});
addParameter(p, 'OverlayLabels', {}, @iscell);
addParameter(p, 'Units',     'kJ/mol', @ischar);
addParameter(p, 'Reference', 'min');
addParameter(p, 'Absolute',  true,  @(x) islogical(x) || isnumeric(x));
addParameter(p, 'Sort',      'none', @ischar);
addParameter(p, 'SaveAs',    '',    @(x) ischar(x) || isstring(x));
addParameter(p, 'Verbose',   true,  @(x) islogical(x) || isnumeric(x));
addParameter(p, 'plot',      false, @(x) islogical(x) || isnumeric(x));
parse(p, files, atoms, varargin{:});
opt   = p.Results;
atoms = atoms(:).';

[fac, units] = energy_factor(opt.Units);

% -------------------------------------------------------------------------
% Main series
% -------------------------------------------------------------------------
flist = file_list(files);
N = numel(flist);
if N == 0
    error('G16_scan_profile: no files found.');
end
types = {'', 'distance', 'angle', 'dihedral'};
ctype = types{numel(atoms)};
[coord, E, method, S2] = read_points(flist, atoms, ctype, opt.Absolute);

switch lower(opt.Sort)
    case 'descend', [~, idx] = sort(coord, 'descend');
    case 'ascend',  [~, idx] = sort(coord, 'ascend');
    case 'none',    idx = (1:N).';
    otherwise, error('G16_scan_profile: Sort must be ascend, descend or none.');
end
coord = coord(idx);  E = E(idx);  method = method(idx);
flist = flist(idx);  S2 = S2(idx);

E0 = reference_energy(opt.Reference, E);
dE = (E - E0) * fac;
[~, iMin] = min(E);
[~, iMax] = max(E);

switch ctype
    case 'distance', clab = sprintf('d(%d-%d) / A', atoms);
    case 'angle',    clab = sprintf('angle(%d-%d-%d) / deg', atoms);
    case 'dihedral', clab = sprintf('dihedral(%d-%d-%d-%d) / deg', atoms);
end

scan.coord      = coord;
scan.coordType  = ctype;
scan.coordLabel = clab;
scan.atoms      = atoms;
scan.E_SCF      = E;
scan.E_ref      = E0;
scan.dE         = dE;
scan.units      = units;
scan.S2         = S2;
scan.method     = method;
scan.files      = flist;
scan.iMin       = iMin;
scan.iMax       = iMax;
scan.absolute   = logical(opt.Absolute);

% -------------------------------------------------------------------------
% Overlay series (same atoms, same energy reference)
% -------------------------------------------------------------------------
ov = opt.Overlay;
if ischar(ov) || isstring(ov), ov = {char(ov)}; end
scan.overlay = struct('coord', {}, 'E_SCF', {}, 'dE', {}, 'S2', {}, ...
                      'method', {}, 'files', {}, 'label', {});
for j = 1:numel(ov)
    fl = file_list(ov{j});
    if isempty(fl)
        warning('G16_scan_profile:overlay', 'no files found for overlay "%s".', ov{j});
        continue
    end
    [c, e, m, s2] = read_points(fl, atoms, ctype, opt.Absolute);
    [c, ii] = sort(c, 'ascend');
    e = e(ii);  m = m(ii);  s2 = s2(ii);  fl = fl(ii);
    if j <= numel(opt.OverlayLabels)
        lab = opt.OverlayLabels{j};
    else
        [fdir, ~] = fileparts(fl{1});
        [~, fdir] = fileparts(fdir);
        lab = sprintf('%s (%s)', m{1}, fdir);
    end
    k = numel(scan.overlay) + 1;
    scan.overlay(k).coord  = c;
    scan.overlay(k).E_SCF  = e;
    scan.overlay(k).dE     = (e - E0) * fac;
    scan.overlay(k).S2     = s2;
    scan.overlay(k).method = m;
    scan.overlay(k).files  = fl;
    scan.overlay(k).label  = lab;
end
scan.created = datestr(now, 'yyyy-mm-dd HH:MM:SS');

if exist('table', 'file') || exist('table', 'builtin')
    [~, names, ext] = cellfun(@fileparts, flist, 'UniformOutput', false);
    scan.table = table(strcat(names, ext), coord, E, dE, S2, ...
        'VariableNames', {'File', 'Coord', 'E_SCF_Hartree', 'dE', 'S2'});
end

% -------------------------------------------------------------------------
% Print
% -------------------------------------------------------------------------
if opt.Verbose
    ulab = strrep(units, '^{-1}', '-1');
    fprintf('\n%-28s %22s %16s %14s %8s\n', 'file', clab, 'E_SCF (Hartree)', ...
            ['dE (' ulab ')'], '<S^2>');
    for k = 1:N
        [~, nm, ex] = fileparts(flist{k});
        tag = '';
        if k == iMin, tag = '  <- min'; end
        if k == iMax, tag = '  <- max'; end
        fprintf('%-28s %22.3f %16.8f %14.2f %8.4f%s\n', [nm ex], coord(k), ...
                E(k), dE(k), S2(k), tag);
    end
    for j = 1:numel(scan.overlay)
        o = scan.overlay(j);
        fprintf('\nOverlay: %s\n', o.label);
        fprintf('%-28s %22s %16s %14s %8s\n', 'file', clab, 'E_SCF (Hartree)', ...
                ['dE (' ulab ')'], '<S^2>');
        for k = 1:numel(o.coord)
            [~, nm, ex] = fileparts(o.files{k});
            fprintf('%-28s %22.3f %16.8f %14.2f %8.4f\n', [nm ex], o.coord(k), ...
                    o.E_SCF(k), o.dE(k), o.S2(k));
        end
    end
    fprintf('\n');
end

% -------------------------------------------------------------------------
% Save and (optionally) plot
% -------------------------------------------------------------------------
if ~isempty(opt.SaveAs)
    save_struct(char(opt.SaveAs), scan);
    if opt.Verbose, fprintf('Saved to %s (variable ''scan'')\n\n', char(opt.SaveAs)); end
end
if opt.plot
    G16_plot_scan_profile(scan);
end
end

% =========================================================================
% Local functions
% =========================================================================
function save_struct(fn, scan) %#ok<INUSD>
if exist('OCTAVE_VERSION', 'builtin')
    save('-v7', fn, 'scan');
else
    save(fn, 'scan');
end
end

function [fac, units] = energy_factor(u)
switch lower(strrep(u, ' ', ''))
    case {'kj/mol', 'kjmol', 'kj'},        fac = 2625.4996;  units = 'kJ/mol';
    case {'kcal/mol', 'kcalmol', 'kcal'},  fac = 627.5095;   units = 'kcal/mol';
    case 'ev',                             fac = 27.211386;  units = 'eV';
    case {'cm-1', 'cm^-1', 'wavenumber'},  fac = 219474.63;  units = 'cm^{-1}';
    case {'hartree', 'ha', 'au', 'a.u.'},  fac = 1;          units = 'Hartree';
    otherwise
        error('G16_scan_profile: unknown units "%s".', u);
end
end

function E0 = reference_energy(ref, E)
if ischar(ref) || isstring(ref)
    switch lower(char(ref))
        case 'min',   E0 = min(E);
        case 'first', E0 = E(1);
        case 'last',  E0 = E(end);
        otherwise, error('G16_scan_profile: unknown Reference "%s".', ref);
    end
elseif iscell(ref) && numel(ref) == 2
    E0 = ref{2};                                  % {'Hartree', value}
elseif isnumeric(ref) && isscalar(ref)
    E0 = E(ref);                                  % point index
else
    error('G16_scan_profile: invalid Reference.');
end
end

function flist = file_list(files)
% Pattern, folder or cell array of names -> column cell array of full paths.
if isstring(files), files = char(files); end
if iscell(files)
    flist = files(:);
    return
end
if isfolder(files)
    d = [dir(fullfile(files, '*.log')); dir(fullfile(files, '*.out'))];
else
    d = dir(files);
end
d = d(~[d.isdir]);
flist = cellfun(@(f, n) fullfile(f, n), {d.folder}, {d.name}, ...
                'UniformOutput', false);
flist = flist(:);
end

function [coord, E, method, S2] = read_points(flist, atoms, ctype, absolute)
% Coordinate (last geometry), last SCF energy and last <S^2> of each file.
N      = numel(flist);
coord  = nan(N, 1);
E      = nan(N, 1);
S2     = nan(N, 1);
method = cell(N, 1);
for k = 1:N
    fn = flist{k};
    if ~isfile(fn)
        error('G16_scan_profile: file not found: %s', fn);
    end
    fid = fopen(fn, 'r');  raw = fread(fid, '*char')';  fclose(fid);
    lines = strsplit(raw, newline);

    if isempty(strfind(raw, 'Normal termination'))                 %#ok<STREMP>
        warning('G16_scan_profile:termination', ...
                '%s: no "Normal termination" found.', fn);
    end

    mol = G16_structure(fn, 'Lines', lines);           % last geometry
    evalc('en = G16_energy(fn, ''Lines'', lines);');   % last SCF energy (quiet)

    if max(atoms) > size(mol.xyz, 1)
        error('G16_scan_profile: atom index %d exceeds Natoms = %d in %s.', ...
              max(atoms), size(mol.xyz, 1), fn);
    end
    X = mol.xyz(atoms, :);
    switch ctype
        case 'distance'
            coord(k) = norm(X(1,:) - X(2,:));
        case 'angle'
            coord(k) = bond_angle(X(1,:), X(2,:), X(3,:));
        case 'dihedral'
            phi = dihedral_angle(X(1,:), X(2,:), X(3,:), X(4,:));
            if absolute, phi = abs(phi); end
            coord(k) = phi;
    end
    E(k)      = en.SCF;
    method{k} = en.method;

    % <S^2>: 0 for restricted closed-shell (RHF/RKS) jobs, value before
    % annihilation for unrestricted jobs, NaN otherwise (e.g. ROHF)
    m1 = upper(en.method(1));
    if m1 == 'U'
        tok = regexp(raw, 'S\*\*2 before annihilation\s+([\d.]+)', 'tokens');
        if ~isempty(tok)
            S2(k) = str2double(tok{end}{1});
        end
    elseif m1 == 'R' && ~strncmpi(en.method, 'RO', 2)
        S2(k) = 0;
    end
end
end

function a = bond_angle(p1, p2, p3)
% Angle p1-p2-p3 in degrees.
u = p1 - p2;  v = p3 - p2;
a = atan2d(norm(cross(u, v)), dot(u, v));
end

function phi = dihedral_angle(p1, p2, p3, p4)
% Dihedral p1-p2-p3-p4 in degrees (-180..180), IUPAC sign convention.
b1 = p2 - p1;  b2 = p3 - p2;  b3 = p4 - p3;
n1 = cross(b1, b2);  n2 = cross(b2, b3);
phi = atan2d(dot(cross(n1, n2), b2 / norm(b2)), dot(n1, n2));
end
