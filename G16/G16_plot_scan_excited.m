function h = G16_plot_scan_excited(sc, varargin)
% G16_PLOT_SCAN_EXCITED  Plots excited states along a scan read by G16_SCAN_EXCITED.
%
%   h = G16_PLOT_SCAN_EXCITED(sc)
%   h = G16_PLOT_SCAN_EXCITED('scan_CNNC_td.mat')
%   h = G16_PLOT_SCAN_EXCITED(sc, 'Name', Value, ...)
%
%   PHASE 2 OF 2 (plotting). Uses only the struct (or the .mat file saved
%   by G16_SCAN_EXCITED): states, units, reference and style can be changed
%   without reading the output files again.
%
%   OPTIONAL NAME-VALUE PAIRS
%   Data
%     'States'      excited states to plot (default [1 2] -> S1, S2)
%     'Mode'        'potential' (default): S0 and Sn curves,
%                       E(Sn) = E(S0) + omega_n, relative to 'Reference'
%                   'excitation': vertical excitation energies omega_n
%                   'wavelength': excitation wavelengths (nm)
%     'Units'       'eV' (default) | 'kcal/mol' | 'kJ/mol'  (potential mode)
%     'Reference'   zero of the potential curves: 'min' (default, lowest S0
%                   point) | 'first' | 'last' | point index
%     'ShowF'       true (default): lower panel with oscillator strengths
%     'FScale'      false (default) | true: marker area proportional to f
%                   in the upper panel (bright states stand out)
%   Appearance
%     'Labels'      legend labels (default 'S_0', 'S_1', ...)
%     'XLabel', 'YLabel', 'Title', 'XLim', 'YLim'
%     'Shade'       [x1 x2] interval to shade (e.g. unstable reference)
%     'ShadeLabel'  text in the shaded interval
%                   (default 'unstable closed-shell reference' if Shade set)
%     'Colors'      [K x 3] RGB rows (S0 first in potential mode)
%     'Markers'     cell array of marker symbols
%     'LineWidth'   default 1.5;   'MarkerSize' default 6;   'FontSize' 12
%     'Legend'      true (default);  'LegendLocation' default 'best'
%     'Figure'      existing figure to draw into (default: new figure)
%   Output
%     'SaveAs'      .pdf | .png | .eps | .svg | .fig
%     'Resolution'  dpi for raster export (default 600)
%
%   OUTPUT  struct h with handles: fig, ax (upper), axF (lower, if any),
%           lines, linesF, shade, legend
%
%   EXAMPLES
%     sc = G16_scan_excited('scan_CNNC_*.log', [4 7 8 9], 'Sort', 'descend', ...
%                           'SaveAs', 'scan_CNNC_td.mat', 'Verbose', false);
%     G16_plot_scan_excited(sc, 'Shade', [60 120], ...
%                           'XLabel', 'dihedral (CNNC)/deg', 'SaveAs', 'scan_exc.pdf');
%     G16_plot_scan_excited('scan_CNNC_td.mat', 'Mode', 'excitation', ...
%                           'States', 1:4, 'ShowF', false, 'FScale', true);
%
%   See also: G16_SCAN_EXCITED, G16_PLOT_SCAN_PROFILE
%
%   Author: Sebastiano Trusso, CNR - Istituto per i Processi Chimico-Fisici (IPCF), Messina, Italy
%   Email: sebastiano.trusso@cnr.it
%   Developed with the assistance of an AI coding tool (Claude, Anthropic), under the author's supervision and review.

% -------------------------------------------------------------------------
% Input struct (or .mat file)
% -------------------------------------------------------------------------
if ischar(sc) || isstring(sc)
    S = load(char(sc));
    fn = fieldnames(S);
    sc = S.(fn{1});
end
if ~isstruct(sc) || ~isfield(sc, 'eV') || ~isfield(sc, 'coord')
    error('G16_plot_scan_excited: input is not a G16_scan_excited struct.');
end

defCols = [0 0 0; 0 0.447 0.741; 0.85 0.33 0.10; 0.47 0.67 0.19; ...
           0.49 0.18 0.56; 0.30 0.75 0.93; 0.64 0.08 0.18];
defMks  = {'o', 's', 'd', '^', 'v', '>', '<'};

p = inputParser;
addParameter(p, 'States',     [1 2], @(x) isnumeric(x) && all(x >= 1));
addParameter(p, 'Mode',       'potential', @ischar);
addParameter(p, 'Units',      'eV',  @ischar);
addParameter(p, 'Reference',  'min');
addParameter(p, 'ShowF',      true,  @(x) islogical(x) || isnumeric(x));
addParameter(p, 'FScale',     false, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'Labels',     {},    @iscell);
addParameter(p, 'XLabel',     sc.coordLabel, @(x) ischar(x) || isstring(x));
addParameter(p, 'YLabel',     '',    @(x) ischar(x) || isstring(x));
addParameter(p, 'Title',      '',    @(x) ischar(x) || isstring(x));
addParameter(p, 'XLim',       [],    @isnumeric);
addParameter(p, 'YLim',       [],    @isnumeric);
addParameter(p, 'Shade',      [],    @isnumeric);
addParameter(p, 'ShadeLabel', 'unstable closed-shell reference', @(x) ischar(x) || isstring(x));
addParameter(p, 'Colors',     defCols, @(x) isnumeric(x) && size(x, 2) == 3);
addParameter(p, 'Markers',    defMks,  @iscell);
addParameter(p, 'LineWidth',  1.5,   @isnumeric);
addParameter(p, 'MarkerSize', 6,     @isnumeric);
addParameter(p, 'FontSize',   12,    @isnumeric);
addParameter(p, 'Legend',     true,  @(x) islogical(x) || isnumeric(x));
addParameter(p, 'LegendLocation', 'best', @ischar);
addParameter(p, 'Figure',     []);
addParameter(p, 'SaveAs',     '',    @(x) ischar(x) || isstring(x));
addParameter(p, 'Resolution', 600,   @isnumeric);
parse(p, varargin{:});
opt = p.Results;

mode = lower(opt.Mode);
if ~any(strcmp(mode, {'potential', 'excitation', 'wavelength'}))
    error('G16_plot_scan_excited: Mode must be potential, excitation or wavelength.');
end
states = opt.States(:).';
bad = states(states > sc.nstates);
if ~isempty(bad)
    warning('G16_plot_scan_excited:states', ...
            'states %s not available (max %d): ignored.', mat2str(bad), sc.nstates);
    states = states(states <= sc.nstates);
end
M = numel(states);

switch lower(strrep(opt.Units, ' ', ''))
    case 'ev',                            fac = 27.211386;  units = 'eV';
    case {'kcal/mol', 'kcalmol', 'kcal'}, fac = 627.5095;   units = 'kcal/mol';
    case {'kj/mol', 'kjmol', 'kj'},       fac = 2625.4996;  units = 'kJ/mol';
    otherwise, error('G16_plot_scan_excited: unknown units "%s".', opt.Units);
end

% -------------------------------------------------------------------------
% Data to plot
% -------------------------------------------------------------------------
[xs, ii] = sort(sc.coord);
E  = sc.E_SCF(ii);
eV = sc.eV(ii, states);
f  = sc.f(ii, states);

ref = opt.Reference;
if ischar(ref) || isstring(ref)
    switch lower(char(ref))
        case 'min',   Eref = min(sc.E_SCF);
        case 'first', Eref = sc.E_SCF(1);
        case 'last',  Eref = sc.E_SCF(end);
        otherwise, error('G16_plot_scan_excited: unknown Reference "%s".', ref);
    end
else
    Eref = sc.E_SCF(ref);
end

stateNames = arrayfun(@(s) sprintf('S_{%d}', s), states, 'UniformOutput', false);
switch mode
    case 'potential'
        E0 = (E - Eref) * fac;
        Y  = [E0, E0 + eV * (fac / 27.211386)];
        names = [{'S_0'}, stateNames];
        ylab  = ['Energy (' units ')'];
        off   = 1;                          % column of S1 in Y
    case 'excitation'
        Y = eV;  names = stateNames;  ylab = 'Excitation energy (eV)';  off = 0;
    case 'wavelength'
        Y = 1239.84193 ./ eV;  names = stateNames;  ylab = 'Wavelength (nm)';  off = 0;
end
for j = 1:min(numel(opt.Labels), numel(names)), names{j} = opt.Labels{j}; end
if ~isempty(opt.YLabel), ylab = char(opt.YLabel); end

% -------------------------------------------------------------------------
% Figure and axes
% -------------------------------------------------------------------------
if isempty(opt.Figure)
    h.fig = figure('Color', 'w');
else
    h.fig = opt.Figure;  figure(h.fig);  clf(h.fig);
end
if opt.ShowF
    h.ax  = subplot(3, 1, [1 2], 'Parent', h.fig);
    h.axF = subplot(3, 1, 3, 'Parent', h.fig);
else
    h.ax  = axes('Parent', h.fig);
    h.axF = [];
end
cols = opt.Colors;  mks = opt.Markers;
col = @(j) cols(mod(j - 1, size(cols, 1)) + 1, :);
mk  = @(j) mks{mod(j - 1, numel(mks)) + 1};
if ~strcmp(mode, 'potential'), cshift = 1; else, cshift = 0; end   % S1 keeps its colour

% upper panel
ax = h.ax;  hold(ax, 'on');
h.shade = shade_region(ax, opt.Shade, Y, opt.YLim);
h.lines = zeros(1, size(Y, 2));
for j = 1:size(Y, 2)
    c = col(j + cshift);
    h.lines(j) = plot(ax, xs, Y(:, j), ['-' mk(j + cshift)], 'Color', c, ...
        'MarkerFaceColor', c, 'LineWidth', opt.LineWidth, 'MarkerSize', opt.MarkerSize);
    js = j - off;                                % excited-state column
    if opt.FScale && js >= 1
        sz = 15 + 300 * f(:, js) / max(max(f(:)), eps);
        scatter(ax, xs, Y(:, j), sz, c, 'filled', 'MarkerEdgeColor', 'k', ...
                'HandleVisibility', 'off');
    end
end
hold(ax, 'off');  grid(ax, 'on');  box(ax, 'on');
set(ax, 'FontSize', opt.FontSize);
ylabel(ax, ylab);
if ~isempty(opt.Title), title(ax, char(opt.Title)); end
if ~isempty(opt.YLim), ylim(ax, opt.YLim); end
h.legend = [];
if opt.Legend
    h.legend = legend(ax, h.lines, names, 'Location', opt.LegendLocation);
end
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

% lower panel: oscillator strengths
h.linesF = [];
if opt.ShowF
    axF = h.axF;  hold(axF, 'on');
    shade_region(axF, opt.Shade, f, []);
    for j = 1:M
        c = col(j + 1);                             % same colour as S_j above
        h.linesF(j) = plot(axF, xs, f(:, j), ['-' mk(j + 1)], 'Color', c, ...
            'MarkerFaceColor', c, 'LineWidth', 0.8 * opt.LineWidth, ...
            'MarkerSize', opt.MarkerSize - 1);
    end
    hold(axF, 'off');  grid(axF, 'on');  box(axF, 'on');
    set(axF, 'FontSize', opt.FontSize);
    ylabel(axF, 'f');  xlabel(axF, char(opt.XLabel));
    linkaxes([ax axF], 'x');
else
    xlabel(ax, char(opt.XLabel));
end

% x range
if ~isempty(opt.XLim)
    set([h.ax h.axF], 'XLim', opt.XLim);
elseif strcmp(sc.coordType, 'dihedral') && (~isfield(sc, 'absolute') || sc.absolute)
    set([h.ax h.axF], 'XLim', [0 180], 'XTick', 0:30:180);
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
function hp = shade_region(ax, x, Y, ylimits)
% Grey band over the interval x = [x1 x2], behind the data.
hp = [];
if isempty(x), return; end
if ~isempty(ylimits)
    lo = ylimits(1);  hi = ylimits(2);  pad = 0;
else
    lo = min(Y(:));  hi = max(Y(:));
    if ~isfinite(lo) || ~isfinite(hi), return; end
    pad = 0.06 * max(hi - lo, eps);
end
hp = patch(ax, [x(1) x(2) x(2) x(1)], [lo - pad, lo - pad, hi + pad, hi + pad], ...
           [0.92 0.92 0.92], 'EdgeColor', 'none', 'HandleVisibility', 'off');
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
