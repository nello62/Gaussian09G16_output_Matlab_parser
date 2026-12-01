function h = G16_plot_scan_profile(scan, varargin)
% G16_PLOT_SCAN_PROFILE  Plots an energy profile read by G16_SCAN_PROFILE.
%
%   h = G16_PLOT_SCAN_PROFILE(scan)
%   h = G16_PLOT_SCAN_PROFILE('scan_CNNC.mat')
%   h = G16_PLOT_SCAN_PROFILE(scan, 'Name', Value, ...)
%
%   PHASE 2 OF 2 (plotting). Draws the relative SCF energy versus the scan
%   coordinate, with the overlay series (e.g. broken-symmetry energies) if
%   present. Only the struct is used: the output files are not read again,
%   so the figure can be restyled, re-referenced or converted to other
%   units at no cost.
%
%   INPUT
%     scan    - struct returned by G16_SCAN_PROFILE, or the name of the
%               .mat file saved with its 'SaveAs' option
%
%   OPTIONAL NAME-VALUE PAIRS
%   Data
%     'Units'       'kJ/mol' | 'kcal/mol' | 'eV' | 'cm-1' | 'Hartree'
%                   (default: units stored in the struct)
%     'Reference'   'stored' (default, same zero as in the struct) | 'min' |
%                   'first' | 'last' | point index | {'Hartree', E0}
%     'Overlay'     true (default) | false | indices of the series to show
%     'MarkMax'     true (default): star on the highest point of the main series
%     'ShowS2'      false (default) | true: annotate overlay points with <S^2>
%   Appearance
%     'Labels'      legend labels {main, overlay1, overlay2, ...}
%                   (default: method of the main series + overlay labels)
%     'XLabel', 'YLabel', 'Title'   axis labels and title (char)
%     'XLim', 'YLim'                axis limits
%     'Shade'       [x1 x2] interval to shade (e.g. unstable region)
%     'ShadeLabel'  text written in the shaded interval
%     'Colors'      [K x 3] RGB rows: main series first, then overlays
%     'Markers'     cell array of marker symbols, same order
%     'LineWidth'   default 1.5
%     'MarkerSize'  default 6
%     'FontSize'    default 12
%     'Legend'      true (default) | false
%     'LegendLocation'  default 'best'
%     'Axes'        existing axes to draw into (default: new figure)
%   Output
%     'SaveAs'      file name: .pdf, .png, .eps, .svg, .fig (export of the
%                   figure; vector formats for pdf/eps/svg)
%     'Resolution'  dpi for raster export (default 600)
%
%   OUTPUT  struct h with graphics handles: fig, ax, main, overlay, max,
%           shade, legend
%
%   EXAMPLES
%     scan = G16_scan_profile('scan_CNNC_*.log', [4 7 8 9], 'Units', 'kcal/mol', ...
%            'Reference', 'first', 'Sort', 'descend', ...
%            'Overlay', {'stability/stab_*.log', 'uopt/uopt_*.log'}, ...
%            'SaveAs', 'scan_CNNC.mat', 'Verbose', false);
%     G16_plot_scan_profile(scan, 'XLabel', 'dihedral (CNNC)/deg', ...
%            'Labels', {'RB3LYP (scan)', 'UB3LYP, scan geometry', ...
%                       'UB3LYP, reoptimized'}, ...
%            'Shade', [60 120], 'ShadeLabel', 'RHF \rightarrow UHF instability', ...
%            'SaveAs', 'scan.pdf');
%
%     % same data in kJ/mol, relative to the lowest point, no overlays
%     G16_plot_scan_profile('scan_CNNC.mat', 'Units', 'kJ/mol', ...
%            'Reference', 'min', 'Overlay', false);
%
%   See also: G16_SCAN_PROFILE, G16_PLOT_SCAN_EXCITED
%
%   Author: Sebastiano Trusso, CNR - Istituto per i Processi Chimico-Fisici (IPCF), Messina, Italy
%   Email: sebastiano.trusso@cnr.it
%   Developed with the assistance of an AI coding tool (Claude, Anthropic), under the author's supervision and review.

% -------------------------------------------------------------------------
% Input struct (or .mat file)
% -------------------------------------------------------------------------
if ischar(scan) || isstring(scan)
    S = load(char(scan));
    fn = fieldnames(S);
    scan = S.(fn{1});
end
if ~isstruct(scan) || ~isfield(scan, 'E_SCF') || ~isfield(scan, 'coord')
    error('G16_plot_scan_profile: input is not a G16_scan_profile struct.');
end

defCols = [0 0.447 0.741; 0.85 0.33 0.10; 0.47 0.67 0.19; ...
           0.49 0.18 0.56; 0.30 0.75 0.93; 0.64 0.08 0.18];
defMks  = {'o', 's', 'd', '^', 'v', '>'};

p = inputParser;
addParameter(p, 'Units',      scan.units, @ischar);
addParameter(p, 'Reference',  'stored');
addParameter(p, 'Overlay',    true);
addParameter(p, 'MarkMax',    true,  @(x) islogical(x) || isnumeric(x));
addParameter(p, 'ShowS2',     false, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'Labels',     {},    @iscell);
addParameter(p, 'XLabel',     scan.coordLabel, @(x) ischar(x) || isstring(x));
addParameter(p, 'YLabel',     '',    @(x) ischar(x) || isstring(x));
addParameter(p, 'Title',      '',    @(x) ischar(x) || isstring(x));
addParameter(p, 'XLim',       [],    @isnumeric);
addParameter(p, 'YLim',       [],    @isnumeric);
addParameter(p, 'Shade',      [],    @isnumeric);
addParameter(p, 'ShadeLabel', '',    @(x) ischar(x) || isstring(x));
addParameter(p, 'Colors',     defCols, @(x) isnumeric(x) && size(x, 2) == 3);
addParameter(p, 'Markers',    defMks,  @iscell);
addParameter(p, 'LineWidth',  1.5,   @isnumeric);
addParameter(p, 'MarkerSize', 6,     @isnumeric);
addParameter(p, 'FontSize',   12,    @isnumeric);
addParameter(p, 'Legend',     true,  @(x) islogical(x) || isnumeric(x));
addParameter(p, 'LegendLocation', 'best', @ischar);
addParameter(p, 'Axes',       []);
addParameter(p, 'SaveAs',     '',    @(x) ischar(x) || isstring(x));
addParameter(p, 'Resolution', 600,   @isnumeric);
parse(p, varargin{:});
opt = p.Results;

% -------------------------------------------------------------------------
% Energies in the requested units and reference
% -------------------------------------------------------------------------
[fac, units] = energy_factor(opt.Units);
E = scan.E_SCF;
ref = opt.Reference;
if (ischar(ref) || isstring(ref)) && strcmpi(ref, 'stored')
    if isfield(scan, 'E_ref'), E0 = scan.E_ref; else, E0 = min(E); end
elseif ischar(ref) || isstring(ref)
    switch lower(char(ref))
        case 'min',   E0 = min(E);
        case 'first', E0 = E(1);
        case 'last',  E0 = E(end);
        otherwise, error('G16_plot_scan_profile: unknown Reference "%s".', ref);
    end
elseif iscell(ref) && numel(ref) == 2
    E0 = ref{2};
elseif isnumeric(ref) && isscalar(ref)
    E0 = E(ref);
else
    error('G16_plot_scan_profile: invalid Reference.');
end
x  = scan.coord;
y  = (E - E0) * fac;
[xs, ii] = sort(x);  ys = y(ii);

% overlay selection
ov = struct('coord', {}, 'E_SCF', {}, 'S2', {}, 'label', {});
if isfield(scan, 'overlay') && ~isempty(scan.overlay)
    sel = opt.Overlay;                 % true/false -> all/none; numbers -> indices
    if islogical(sel)
        if all(sel), sel = 1:numel(scan.overlay); else, sel = []; end
    end
    sel = sel(sel >= 1 & sel <= numel(scan.overlay));
    for j = sel(:).'
        o = scan.overlay(j);
        ov(end+1) = struct('coord', o.coord, 'E_SCF', o.E_SCF, ...
                           'S2', o.S2, 'label', o.label);    %#ok<AGROW>
    end
end

% legend labels
if isfield(scan, 'method') && ~isempty(scan.method)
    lab0 = sprintf('%s (scan)', scan.method{1});
else
    lab0 = 'scan';
end
labels = [{lab0}, {ov.label}];
for j = 1:min(numel(opt.Labels), numel(labels))
    labels{j} = opt.Labels{j};
end

% -------------------------------------------------------------------------
% Plot
% -------------------------------------------------------------------------
if isempty(opt.Axes)
    h.fig = figure('Color', 'w');
    h.ax  = axes('Parent', h.fig);
else
    h.ax  = opt.Axes;
    h.fig = ancestor(h.ax, 'figure');
end
ax = h.ax;
hold(ax, 'on');
cols = opt.Colors;  mks = opt.Markers;
col = @(j) cols(mod(j - 1, size(cols, 1)) + 1, :);
mk  = @(j) mks{mod(j - 1, numel(mks)) + 1};

% shaded interval (drawn first, behind the data)
h.shade = [];
if ~isempty(opt.Shade)
    allY = ys;
    for j = 1:numel(ov), allY = [allY; (ov(j).E_SCF - E0) * fac]; end %#ok<AGROW>
    lo = min(allY);  hi = max(allY);  pad = 0.08 * max(hi - lo, eps);
    if ~isempty(opt.YLim), lo = opt.YLim(1); hi = opt.YLim(2); pad = 0; end
    h.shade = patch(ax, [opt.Shade(1) opt.Shade(2) opt.Shade(2) opt.Shade(1)], ...
        [lo - pad, lo - pad, hi + pad, hi + pad], [0.92 0.92 0.92], ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
end

h.main = plot(ax, xs, ys, ['-' mk(1)], 'Color', col(1), 'MarkerFaceColor', col(1), ...
              'LineWidth', opt.LineWidth, 'MarkerSize', opt.MarkerSize);
h.overlay = [];
for j = 1:numel(ov)
    c = col(j + 1);
    yo = (ov(j).E_SCF - E0) * fac;
    h.overlay(j) = plot(ax, ov(j).coord, yo, ['--' mk(j + 1)], 'Color', c, ...
        'MarkerFaceColor', c, 'LineWidth', 0.8 * opt.LineWidth, ...
        'MarkerSize', opt.MarkerSize + 1);
    if opt.ShowS2
        for k = 1:numel(yo)
            if isfinite(ov(j).S2(k))
                text(ax, ov(j).coord(k), yo(k), sprintf('  %.2f', ov(j).S2(k)), ...
                     'Color', c, 'FontSize', opt.FontSize - 3, ...
                     'VerticalAlignment', 'top');
            end
        end
    end
end
h.max = [];
if opt.MarkMax
    [~, im] = max(ys);
    h.max = plot(ax, xs(im), ys(im), 'p', 'MarkerSize', 2.3 * opt.MarkerSize, ...
                 'MarkerFaceColor', [0.93 0.69 0.13], 'MarkerEdgeColor', 'k', ...
                 'HandleVisibility', 'off');
end
hold(ax, 'off');
grid(ax, 'on');  box(ax, 'on');
set(ax, 'FontSize', opt.FontSize);

xlabel(ax, char(opt.XLabel));
if isempty(opt.YLabel)
    ylabel(ax, ['\DeltaE_{SCF} (' units ')']);
else
    ylabel(ax, char(opt.YLabel));
end
if ~isempty(opt.Title), title(ax, char(opt.Title)); end
if ~isempty(opt.XLim)
    xlim(ax, opt.XLim);
elseif isfield(scan, 'coordType') && strcmp(scan.coordType, 'dihedral') ...
        && (~isfield(scan, 'absolute') || scan.absolute)
    set(ax, 'XLim', [0 180], 'XTick', 0:30:180);
end
if ~isempty(opt.YLim), ylim(ax, opt.YLim); end

if ~isempty(opt.Shade) && ~isempty(opt.ShadeLabel)
    yl = ylim(ax);
    if isempty(opt.YLim)                     % headroom for the label
        yl(2) = yl(2) + 0.10 * diff(yl);
        ylim(ax, yl);
    end
    text(ax, mean(opt.Shade), yl(2) - 0.03 * diff(yl), char(opt.ShadeLabel), ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
         'FontSize', opt.FontSize - 3, 'Color', [0.35 0.35 0.35]);
end

h.legend = [];
if opt.Legend && ~isempty(ov)
    h.legend = legend(ax, [h.main h.overlay], labels, ...
                      'Location', opt.LegendLocation, 'Interpreter', 'tex');
end

% -------------------------------------------------------------------------
% Export
% -------------------------------------------------------------------------
if ~isempty(opt.SaveAs)
    export_figure(h.fig, char(opt.SaveAs), opt.Resolution);
end
end

% =========================================================================
% Local functions
% =========================================================================
function [fac, units] = energy_factor(u)
switch lower(strrep(u, ' ', ''))
    case {'kj/mol', 'kjmol', 'kj'},        fac = 2625.4996;  units = 'kJ/mol';
    case {'kcal/mol', 'kcalmol', 'kcal'},  fac = 627.5095;   units = 'kcal/mol';
    case 'ev',                             fac = 27.211386;  units = 'eV';
    case {'cm-1', 'cm^{-1}', 'cm^-1', 'wavenumber'}, fac = 219474.63; units = 'cm^{-1}';
    case {'hartree', 'ha', 'au', 'a.u.'},  fac = 1;          units = 'Hartree';
    otherwise
        error('G16_plot_scan_profile: unknown units "%s".', u);
end
end

function export_figure(fig, fn, dpi)
[~, ~, ext] = fileparts(fn);
switch lower(ext)
    case '.fig'
        savefig(fig, fn);
    case {'.pdf', '.eps', '.svg'}
        if exist('exportgraphics', 'file')
            exportgraphics(fig, fn, 'ContentType', 'vector');
        else
            print(fig, fn, ['-d' ext(2:end)]);
        end
    otherwise
        if exist('exportgraphics', 'file')
            exportgraphics(fig, fn, 'Resolution', dpi);
        else
            print(fig, fn, '-dpng', sprintf('-r%d', dpi));
        end
end
end
