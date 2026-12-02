function test_irc_read()
%TEST_IRC_READ  Tests for G16_irc_read: a REAL Gaussian 16 IRC log
%   (tests/data/irc_rot_U_rev.log -- 56-point reverse-only IRC from a
%   rotation-TS search, UB3LYP, Normal termination, TS geometry taken from
%   an 'Input orientation' block + its SCF energy) plus small synthetic
%   logs covering code paths the real file doesn't exercise: a TS read
%   from a checkpoint echo (both the comma- and whitespace-separated
%   column formats seen in real G16 'Structure from the checkpoint file'
%   blocks), the HPC-corrector energy source, an incomplete/error-
%   terminated job with both branches, and the wrong-file-type error.
%
%   Run with the toolbox on the path:
%     addpath(genpath('<repo>/G16'));
%     test_irc_read

here = fileparts(mfilename('fullpath'));
nfail = 0;

% -------------------------------------------------------------------------
% Real data: irc_rot_U_rev.log
% -------------------------------------------------------------------------
I = G16_irc_read(fullfile(here, 'data', 'irc_rot_U_rev.log'));
nfail = nfail + check(I.completed, 'real: Normal termination');
nfail = nfail + check(I.n_reverse == 56 && I.n_forward == 0, 'real: 56 reverse points, 0 forward');
nfail = nfail + check(I.i_ts == 57, 'real: TS is the last (57th) point');
nfail = nfail + check(strcmp(I.E_source{I.i_ts}, 'scf'), 'real: TS energy source is SCF');
nfail = nfail + check(I.Natoms == 24, 'real: 24 atoms');
nfail = nfail + check(strcmp(I.symbols{1}, 'C') && strcmp(I.symbols{7}, 'N'), 'real: symbols C.../N...');
% The TS is the highest-energy point of an IRC by construction: every
% other point's energy, relative to the TS, must be <= 0.
nfail = nfail + check(all(I.dE_kcal <= 1e-6), 'real: TS is the energy maximum');
nfail = nfail + check(abs(I.rxcoord(I.i_ts)) < 1e-9, 'real: reaction coordinate is 0 at the TS');
% Reverse branch ordered far -> near (point numbers descending to 1)
nfail = nfail + check(all(diff(I.point(1:I.n_reverse)) < 0), 'real: reverse points ordered far->near');
[~, phi] = G16_get_dihedral(I.mol(I.i_ts), [6 7 8 9], 'Verbose', false);
nfail = nfail + check(~isnan(phi), 'real: TS geometry usable with G16_get_dihedral');

% -------------------------------------------------------------------------
% Synthetic: TS from a comma-separated checkpoint echo, forward x2 +
% reverse x1, HPC-corrected energies, stops with a corrector error.
% -------------------------------------------------------------------------
f1 = write_irc_comma_chk(tempname());
I1 = G16_irc_read(f1);
nfail = nfail + check(isequal(I1.direction, {'REVERSE';'TS';'FORWARD';'FORWARD'}), ...
                      'synthetic: direction order REVERSE,TS,FORWARD,FORWARD');
nfail = nfail + check(I1.i_ts == 2 && I1.n_forward == 2 && I1.n_reverse == 1, ...
                      'synthetic: i_ts/n_forward/n_reverse');
nfail = nfail + check(max(abs(I1.rxcoord - [-0.1; 0; 0.1; 0.2])) < 1e-9, 'synthetic: rxcoord');
nfail = nfail + check(max(abs(I1.E - [-151.102; -151.1; -151.101; -151.105])) < 1e-9, 'synthetic: E');
nfail = nfail + check(strcmp(I1.E_source{I1.i_ts}, 'chk'), 'synthetic: TS energy source is chk');
nfail = nfail + check(strcmp(I1.E_source{1}, 'hpc_corrected'), 'synthetic: path energy source is hpc_corrected');
nfail = nfail + check(~I1.completed && ~isempty(strfind(I1.status, 'corrector')), ...
                      'synthetic: incomplete, corrector error reported');
nfail = nfail + check(I1.max_points == 2 && strcmp(I1.scheme, 'HPC'), 'synthetic: max_points/scheme');
[~, phi_ts] = G16_get_dihedral(I1.mol(I1.i_ts), [1 2 3 4], 'Verbose', false);
nfail = nfail + check(abs(phi_ts - 90) < 1e-3, 'synthetic: TS dihedral from comma chk echo');

% -------------------------------------------------------------------------
% Synthetic: TS from a whitespace-separated checkpoint echo (no Z-matrix
% in the chk), TS energy falls back to the SCF right before "Point
% Number: 0" (no "Energy From Chk" line in this one).
% -------------------------------------------------------------------------
f2 = write_irc_whitespace_chk(tempname());
I2 = G16_irc_read(f2);
nfail = nfail + check(isequal(I2.direction, {'TS';'FORWARD'}), 'ws-chk: direction order TS,FORWARD');
nfail = nfail + check(strcmp(I2.E_source{1}, 'scf'), 'ws-chk: TS energy source is scf');
nfail = nfail + check(abs(I2.E(1) - (-151.1)) < 1e-9, 'ws-chk: TS energy value');
nfail = nfail + check(I2.completed, 'ws-chk: Normal termination');
[~, phi_ts2] = G16_get_dihedral(I2.mol(1), [1 2 3 4], 'Verbose', false);
nfail = nfail + check(abs(phi_ts2 - 90) < 1e-3, 'ws-chk: TS dihedral from whitespace chk echo');

% -------------------------------------------------------------------------
% Wrong file type: no IRC marker in the file at all
% -------------------------------------------------------------------------
f3 = write_plain_log(tempname());
threw = false;
try
    G16_irc_read(f3);
catch
    threw = true;
end
nfail = nfail + check(threw, 'wrong file type: error raised when no IRC found');

if nfail == 0
    fprintf('\nAll irc_read tests passed.\n');
else
    error('%d irc_read test(s) failed.', nfail);
end
end

% -------------------------------------------------------------------------
function n = check(cond, msg)
if cond, fprintf('  ok    %s\n', msg); n = 0;
else,    fprintf('  FAIL  %s\n', msg); n = 1;
end
end

% =========================================================================
function xyz = hooh(phi_deg)
% H-O-O-H with dihedral phi (deg): O1 at origin, O2 on x.
p = deg2rad(phi_deg);
xyz = [1, -0.3, 0.9, 0.0; 8, 0.0, 0.0, 0.0; 8, 1.45, 0.0, 0.0; ...
       1, 1.75, 0.9*cos(p), 0.9*sin(p)];
end

function L = orientation_lines(xyz, label)
sep = [' ' repmat('-', 1, 69)];
L = {['                          ' label ':'], sep, ...
     ' Center     Atomic      Atomic             Coordinates (Angstroms)', ...
     ' Number     Number       Type             X           Y           Z', sep};
for n = 1:size(xyz, 1)
    L{end+1} = sprintf(' %6d %10d %11d %15.6f %11.6f %11.6f', ...
                        n, xyz(n,1), 0, xyz(n,2), xyz(n,3), xyz(n,4)); %#ok<AGROW>
end
L{end+1} = sep;
end

function L = point_lines(n, direction, path, phi, e, rx)
sep = [' ' repmat('-', 1, 69)];
L = {sprintf(' Point Number  %d in %s path direction.', n, direction)};
L = [L, orientation_lines(hooh(phi + 2.0), 'Input orientation')];
L = [L, {sprintf(' SCF Done:  E(RwB97XD) =  %.9f     A.U. after   9 cycles', e + 0.0005), ...
         sprintf('   Corrected End Point Energy =  %.6f', e), ...
         sprintf(' Point Number:  %d          Path Number:   %d', n, path), ...
         '                    CURRENT STRUCTURE', ...
         '                Cartesian Coordinates (Ang):', sep, ...
         ' Center     Atomic                     Coordinates (Angstroms)', ...
         ' Number     Number                        X           Y           Z', sep}];
xyz = hooh(phi);
for k = 1:size(xyz, 1)
    L{end+1} = sprintf(' %6d %10d %27.6f %11.6f %11.6f', k, xyz(k,1), xyz(k,2), xyz(k,3), xyz(k,4)); %#ok<AGROW>
end
L = [L, {sep, sprintf('   NET REACTION COORDINATE UP TO THIS POINT =    %.5f', rx)}];
end

function write_lines(filename, L)
fid = fopen(filename, 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
end

function f = write_irc_comma_chk(f)
L = {' Entering Link 1 = C:\G16W\l1.exe PID=      1.', ' Gaussian 16, Revision C.01,'};
L = [L, orientation_lines(hooh(90.0), 'Input orientation')];
L = [L, {' SCF Done:  E(RwB97XD) =  -151.100000000     A.U. after   9 cycles', ...
         '    -- Stationary point found.', ...
         ' Normal termination of Gaussian 16 at Mon Nov 02 21:56:49 2026.'}];
L = [L, {' Entering Link 1 = C:\G16W\l1.exe PID=      2.', ...
         ' Structure from the checkpoint file:  "ts.chk"', ...
         ' Charge =  0 Multiplicity = 1', ...
         ' H,0,-0.3,0.9,0.0', ' O,0,0.0,0.0,0.0', ' O,0,1.45,0.0,0.0', ' H,0,1.75,0.0,0.9', ...
         ' Recover connectivity data from disk.', ...
         ' IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC', ...
         ' Maximum points per path      =  2', ...
         ' Step size                    =   0.100 bohr', ...
         ' Integration scheme           = HPC', ...
         '   Energy From Chk =   -151.1000000', ...
         ' Point Number:   0          Path Number:   1'}];
L = [L, point_lines(1, 'FORWARD', 1, 100.0, -151.101, 0.1)];
L = [L, point_lines(2, 'FORWARD', 1, 110.0, -151.105, 0.2)];
L = [L, {' Beginning calculation of the REVERSE path.'}];
L = [L, point_lines(1, 'REVERSE', 2, 80.0, -151.102, 0.1)];
L = [L, {' Maximum number of corrector steps exceded.', ...
         ' Error termination via Lnk1e in C:\G16W\l123.exe at Tue Nov 03 00:47:37 2026.'}];
f = [f '.log'];
write_lines(f, L);
end

function f = write_irc_whitespace_chk(f)
L = {' Entering Link 1 = C:\G16W\l1.exe PID=      1.', ...
     ' Structure from the checkpoint file:  "ts.chk"', ...
     ' No Z-Matrix found in chk file; cartesian coordinates used.', ...
     '  H                                                -0.300000      0.900000      0.000000', ...
     '  O                                                 0.000000      0.000000      0.000000', ...
     '  O                                                 1.450000      0.000000      0.000000', ...
     '  H                                                 1.750000      0.000000      0.900000', ...
     ' Recover connectivity data from disk.', ...
     ' IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC', ...
     ' Maximum points per path      =  1', ...
     ' Step size                    =   0.100 bohr', ...
     ' Integration scheme           = LQA', ...
     ' SCF Done:  E(RwB97XD) =  -151.100000000     A.U. after   9 cycles', ...
     ' Point Number:   0          Path Number:   1'};
L = [L, point_lines(1, 'FORWARD', 1, 100.0, -151.101, 0.1)];
L = [L, {' Normal termination of Gaussian 16 at Tue Nov 03 00:47:37 2026.'}];
f = [f '.log'];
write_lines(f, L);
end

function f = write_plain_log(f)
L = {' Entering Link 1 = C:\G16W\l1.exe PID=      1.', ...
     ' Normal termination of Gaussian 16 at Mon Nov 02 21:56:49 2026.'};
f = [f '.log'];
write_lines(f, L);
end
