function test_scan_excited()
%TEST_SCAN_EXCITED  Tests for G16_scan_excited / G16_plot_scan_excited on
%   two REAL Gaussian 16 scan points (azobenzene CNNC dihedral, Opt=
%   ModRedundant + --Link1-- TD=(NStates=10)): tests/data/scan_CNNC_090.log
%   (CNNC frozen at 90 deg) and tests/data/scan_CNNC_180.log (180 deg, the
%   trans minimum). Expected numbers below are cross-checked against the
%   independently-computed values in the source study's own results table
%   (S1 at 90 deg: 0.447 eV, f=0.0188; S1 at 180 deg: 2.552 eV; relaxed-scan
%   dE(90 vs 180) = 47.2 kcal/mol).
%
%   Run with the toolbox on the path:
%     addpath(genpath('<repo>/G16'));
%     test_scan_excited

here = fileparts(mfilename('fullpath'));
files = {fullfile(here, 'data', 'scan_CNNC_090.log'), ...
         fullfile(here, 'data', 'scan_CNNC_180.log')};

nfail = 0;

% -------------------------------------------------------------------------
% G16_scan_profile on the same two real files (ground-state energetics)
% -------------------------------------------------------------------------
s = G16_scan_profile(files, [4 7 8 9], 'Units', 'kcal/mol', 'Verbose', false);
% Tolerance 1e-3, not 1e-6: the frozen CNNC value in the real log is only
% achieved up to the optimizer's convergence and printed with 6 decimal
% digits, so the coordinate recovered via atan2d is 90 +/- ~1e-6 geometric
% precision amplified somewhat by the dihedral formula -- a few 1e-3 is a
% generous, still-tight bound for this, not a real discrepancy.
nfail = nfail + check(max(abs(s.coord - [90; 180])) < 1e-3, 'profile: CNNC coordinate');
nfail = nfail + check(abs(s.dE(1) - 47.1858) < 1e-3, 'profile: relative energy (90 vs 180)');
nfail = nfail + check(all(s.S2 == 0), 'profile: <S^2> = 0 (restricted)');
nfail = nfail + check(strcmpi(s.method{1}, 'RB3LYP'), 'profile: method string');

% -------------------------------------------------------------------------
% G16_scan_excited: TD-DFT states along the same scan
% -------------------------------------------------------------------------
sc = G16_scan_excited(files, [4 7 8 9], 'Verbose', false);
nfail = nfail + check(max(abs(sc.coord - [90; 180])) < 1e-3, 'excited: CNNC coordinate');  % see note above
nfail = nfail + check(sc.nstates == 10, 'excited: 10 states stored (NStates=10)');
nfail = nfail + check(abs(sc.eV(1,1) - 0.4473) < 1e-3, 'excited: S1 energy at CNNC=90');
nfail = nfail + check(abs(sc.f(1,1)  - 0.0188) < 1e-3, 'excited: S1 oscillator strength at CNNC=90');
nfail = nfail + check(abs(sc.eV(2,1) - 2.5522) < 1e-3, 'excited: S1 energy at CNNC=180');
nfail = nfail + check(~isempty(sc.label{1,1}) && contains(sc.label{1,1}, 'Singlet'), ...
                      'excited: state label present');

mat = [tempname '.mat'];
G16_scan_excited(files, [4 7 8 9], 'SaveAs', mat, 'Verbose', false);
nfail = nfail + check(isfile(mat), 'excited: SaveAs wrote a .mat file');

% -------------------------------------------------------------------------
% Plotting: all three modes, from the struct and from the saved .mat file,
% with ShowF and the shaded/labelled "unstable reference" region (this is
% also what exercises the headroom-for-label fix shared with
% G16_plot_scan_profile).
% -------------------------------------------------------------------------
h1 = G16_plot_scan_excited(sc, 'States', 1:2, 'Shade', [60 120]);
nfail = nfail + check(numel(h1.lines) == 3, 'plot (potential): S0 + S1 + S2 lines'); % off=1
nfail = nfail + check(~isempty(h1.axF), 'plot: oscillator-strength panel present');
close(h1.fig);

h2 = G16_plot_scan_excited(mat, 'Mode', 'excitation', 'States', 1, 'ShowF', false);
y = get(h2.lines(1), 'YData');
nfail = nfail + check(max(abs(sort(y) - sort([0.4473 2.5522]))) < 1e-3, ...
                      'plot (excitation, from .mat): S1 values');
nfail = nfail + check(isempty(h2.axF), 'plot: no F panel when ShowF=false');
close(h2.fig);

h3 = G16_plot_scan_excited(sc, 'Mode', 'wavelength', 'States', 1);
yw = get(h3.lines(1), 'YData');
nfail = nfail + check(max(abs(sort(yw) - sort(1239.84193 ./ [0.4473 2.5522]))) < 1, ...
                      'plot (wavelength): S1 values');
close(h3.fig);

if nfail == 0
    fprintf('\nAll scan_excited tests passed.\n');
else
    error('%d scan_excited test(s) failed.', nfail);
end
end

% -------------------------------------------------------------------------
function n = check(cond, msg)
if cond, fprintf('  ok    %s\n', msg); n = 0;
else,    fprintf('  FAIL  %s\n', msg); n = 1;
end
end
