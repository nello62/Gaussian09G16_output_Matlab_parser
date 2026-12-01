function test_scan_profile()
%TEST_SCAN_PROFILE  Tests for G16_scan_profile / G16_plot_scan_profile and
%   their G09 counterparts (if G09 is on the path), on synthetic output
%   files written to a temporary folder (H-C-C-H with known geometry).
%
%   Run with the toolbox on the path:
%     addpath(genpath('<repo>/G16')); addpath(genpath('<repo>/G09'));
%     test_scan_profile

tmp = tempname;  mkdir(tmp);  mkdir(fullfile(tmp, 'bs'));
cleanup = onCleanup(@() rmdir(tmp, 's'));
write_log(fullfile(tmp, 'scan_180.log'), 180, -1.000, 'RB3LYP', [], true);
write_log(fullfile(tmp, 'scan_090.log'),  90, -0.950, 'RB3LYP', [], true);
write_log(fullfile(tmp, 'scan_000.log'),   0, -0.980, 'RB3LYP', [], true);
write_log(fullfile(tmp, 'bs', 'bs_090.log'), 90, -0.970, 'UB3LYP', 1.04, true);
write_log(fullfile(tmp, 'neg.log'), -60, -1.0, 'RB3LYP', [], true);

nfail = 0;
versions = {'G16'};
if exist('G09_scan_profile', 'file'), versions{end+1} = 'G09'; end
for v = versions
    rd = str2func([v{1} '_scan_profile']);
    pl = str2func([v{1} '_plot_scan_profile']);
    t  = [v{1} ': '];

    s = rd(fullfile(tmp, 'scan_*.log'), [1 2 3 4], 'Units', 'Hartree', ...
           'Sort', 'descend', 'Overlay', fullfile(tmp, 'bs'), 'Verbose', false);
    nfail = nfail + check(max(abs(s.coord - [180; 90; 0])) < 1e-6, [t 'dihedral values']);
    nfail = nfail + check(max(abs(s.dE - [0; 0.050; 0.020])) < 1e-9, [t 'relative energies']);
    nfail = nfail + check(all(s.S2 == 0), [t '<S^2> = 0 for restricted']);
    nfail = nfail + check(s.iMin == 1 && s.iMax == 2, [t 'iMin / iMax']);
    nfail = nfail + check(abs(s.overlay(1).S2 - 1.04) < 1e-9, [t 'overlay <S^2>']);
    nfail = nfail + check(abs(s.overlay(1).dE - 0.030) < 1e-9, [t 'overlay same reference']);

    s2 = rd(fullfile(tmp, 'scan_*.log'), [1 2 3 4], 'Units', 'kcal/mol', ...
            'Reference', 'first', 'Sort', 'ascend', 'Verbose', false);
    nfail = nfail + check(abs(s2.dE(3) + 0.020 * 627.5095) < 1e-6, [t 'kcal/mol, Reference first']);
    d = rd(fullfile(tmp, 'scan_*.log'), [2 3], 'Verbose', false);
    nfail = nfail + check(all(abs(d.coord - 1.5) < 1e-6), [t 'bond length']);
    a = rd(fullfile(tmp, 'scan_*.log'), [1 2 3], 'Verbose', false);
    nfail = nfail + check(all(abs(a.coord - 90) < 1e-6), [t 'bond angle']);
    n = rd({fullfile(tmp, 'neg.log')}, [1 2 3 4], 'Absolute', false, 'Verbose', false);
    % Tolerance 1e-3, not 1e-6: WRITE_LOG prints coordinates with only 6
    % decimal digits (as a real Gaussian log would), and the dihedral's
    % atan2d-based formula amplifies that text round-trip error for a
    % non-special angle like -60 deg (exact for 0/90/180, used elsewhere
    % in this test, with no such amplification).
    nfail = nfail + check(abs(n.coord + 60) < 1e-3, [t 'signed dihedral']);

    mat = fullfile(tmp, [v{1} '_scan.mat']);
    rd(fullfile(tmp, 'scan_*.log'), [1 2 3 4], 'Overlay', fullfile(tmp, 'bs'), ...
       'SaveAs', mat, 'Verbose', false);
    h = pl(mat, 'Units', 'eV', 'Shade', [60 120], 'ShadeLabel', 'unstable', 'ShowS2', true);
    y = get(h.main, 'YData');
    nfail = nfail + check(abs(max(y) - 0.050 * 27.211386) < 1e-6, [t 'plot from .mat, eV']);
    nfail = nfail + check(numel(h.overlay) == 1 && ~isempty(h.legend), [t 'overlay and legend']);
    close(h.fig);
end

if nfail == 0
    fprintf('\nAll scan_profile tests passed.\n');
else
    error('%d scan_profile test(s) failed.', nfail);
end
end

% -------------------------------------------------------------------------
function n = check(cond, msg)
if cond, fprintf('  ok    %s\n', msg); n = 0;
else,    fprintf('  FAIL  %s\n', msg); n = 1;
end
end

function write_log(fn, phi, E, method, s2, normal)
% Minimal Gaussian-like output: H-C-C-H with dihedral phi, one SCF energy.
X = [0 1 0; 0 0 0; 1.5 0 0; 1.5 cosd(phi) sind(phi)];
Z = [1 6 6 1];
fid = fopen(fn, 'w');
fprintf(fid, ' Standard orientation:\n');
fprintf(fid, ' ---------------------------------------------------------------------\n');
fprintf(fid, ' Center     Atomic      Atomic             Coordinates (Angstroms)\n');
fprintf(fid, ' Number     Number       Type             X           Y           Z\n');
fprintf(fid, ' ---------------------------------------------------------------------\n');
for i = 1:4
    fprintf(fid, '%7d%11d%12d%16.6f%12.6f%12.6f\n', i, Z(i), 0, X(i,:));
end
fprintf(fid, ' ---------------------------------------------------------------------\n');
fprintf(fid, ' SCF Done:  E(%s) =  %.9f     A.U. after   10 cycles\n', method, E);
if ~isempty(s2)
    fprintf(fid, ' S**2 before annihilation     %.4f,   after     0.4000\n', s2);
end
if normal
    fprintf(fid, ' Normal termination of Gaussian 16 at Mon Dec  1 12:00:00 2026.\n');
end
fclose(fid);
end
