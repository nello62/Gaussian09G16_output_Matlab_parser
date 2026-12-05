function en = G09_energy(filename, varargin)
% G09_ENERGY  Extracts SCF energy and thermochemistry from a Gaussian 09 output file.
%
%   en = G09_ENERGY(filename)
%   en = G09_ENERGY(filename, 'step', 'last')
%   en = G09_ENERGY(filename, 'step', N)
%
%   OUTPUT  struct en with fields (all in Hartree unless stated):
%       .SCF          SCF energy (Hartree): HF or DFT; for post-HF jobs
%                     this is only the HF reference, see E_elec
%       .method       method string, e.g. 'RB3LYP'
%       .MP2 .MP3 .MP4D .MP4DQ .MP4SDQ .MP4SDTQ
%                     Moller-Plesset energies (Hartree), NaN if absent
%       .CCSD .CCSD_T .QCISD .QCISD_T
%                     coupled-cluster / QCI ground-state energies, NaN if absent
%       .E_elec       best ground-state electronic energy of the selected
%                     step: CCSD(T) > QCISD(T) > CCSD > QCISD > MP4 > MP3 > MP2 > SCF
%       .E_elec_method char, which of the above E_elec is (e.g. 'CCSD')
%                     Post-HF values are taken between the selected SCF Done
%                     and the next one, so 'step' also selects the --Link1--
%                     job in multi-step files.
%       .ZPE_corr     zero-point correction (Hartree)
%       .U_corr       thermal correction to energy (Hartree)
%       .H_corr       thermal correction to enthalpy (Hartree)
%       .G_corr       thermal correction to Gibbs free energy (Hartree)
%       .E0           SCF + ZPE (Hartree)
%       .H            SCF + H_corr (Hartree)
%       .G            SCF + G_corr (Hartree)
%       .S_JmolK      entropy S (J mol-1 K-1)
%       .ZPE_kJ       zero-point energy (kJ/mol)
%       .T            temperature (K)
%       .P            pressure (atm)
%       .has_thermo   logical
%       .G_kJ         G in kJ/mol
%       .H_kJ         H in kJ/mol
%       .filename     char
%
%   Optional parameters also include:
%       'Lines'  - pre-read cell array of file lines (from G09_READ_LINES),
%                  to skip re-reading the file when it has already been
%                  read elsewhere (e.g. G09_READ_ALL). Default {} (read
%                  the file normally).
%
%   Author: Sebastiano Trusso, CNR - Istituto per i Processi Chimico-Fisici (IPCF), Messina, Italy
%   Email: sebastiano.trusso@cnr.it
%   Developed with the assistance of an AI coding tool (Claude, Anthropic), under the author's supervision and review.

% -------------------------------------------------------------------------
p = inputParser;
addRequired(p,  'filename', @ischar);
addParameter(p, 'step',     'last', @(x) ischar(x) || isnumeric(x));
addParameter(p, 'Lines',    {},     @iscell);
parse(p, filename, varargin{:});
step_req = p.Results.step;

lines = p.Results.Lines;
if isempty(lines)
    lines = G09_read_lines(filename);
end

% -------------------------------------------------------------------------
% Collect all SCF Done lines
% -------------------------------------------------------------------------
scf_vals    = [];
scf_methods = {};
scf_lines   = [];

for k = 1:numel(lines)
    ln = lines{k};
    tok = regexp(ln, 'SCF Done:\s+E\((\S+)\)\s*=\s*([-\d.]+)', 'tokens', 'once');
    if ~isempty(tok)
        scf_methods{end+1} = tok{1}; %#ok<AGROW>
        scf_vals(end+1)    = str2double(tok{2}); %#ok<AGROW>
        scf_lines(end+1)   = k;      %#ok<AGROW>
    end
end

if isempty(scf_vals)
    error('G09_energy: no "SCF Done" line found in %s', filename);
end

n_scf = numel(scf_vals);
if ischar(step_req)
    si = n_scf - 1 + (strcmp(lower(step_req),'last') - strcmp(lower(step_req),'last'));
    % simpler:
    if strcmp(lower(step_req), 'last'),  si = n_scf;
    elseif strcmp(lower(step_req), 'first'), si = 1;
    else, error('G09_energy: step must be ''first'', ''last'', or an integer.');
    end
else
    si = round(step_req);
    if si < 1 || si > n_scf
        error('G09_energy: step %d out of range [1, %d].', si, n_scf);
    end
end

SCF    = scf_vals(si);
method = scf_methods{si};

% -------------------------------------------------------------------------
% Post-HF energies (MP2/MP3/MP4, CCSD, CCSD(T), QCISD, QCISD(T))
% -------------------------------------------------------------------------
% Searched between the selected SCF Done and the next one, so that each
% step of a multi-step (--Link1--) file gets its own values. Patterns:
%  E2 =    -0.9665599569D+00 EUMP2 =    -0.24807023776437D+03
%  E3=       -0.23850439D-01        EUMP3=      -0.24809408820D+03
%  E4(SDQ)=  -0.79545540D-02        UMP4(SDQ)=  -0.24810204276D+03
%  Wavefunction amplitudes converged. E(Corr)=     -248.09957436
%     (despite the label, this is the TOTAL CCSD/QCISD energy)
%  CCSD(T)= -0.24812345678D+03
if si < n_scf
    k_end = scf_lines(si+1) - 1;
else
    k_end = numel(lines);
end
dnum = @(s) str2double(strrep(strrep(s, 'D', 'E'), 'd', 'e'));

MP2 = NaN; MP3 = NaN; MP4D = NaN; MP4DQ = NaN; MP4SDQ = NaN; MP4SDTQ = NaN;
CCSD = NaN; CCSD_T = NaN; QCISD = NaN; QCISD_T = NaN;
cc_kind = 'CCSD';
for k = scf_lines(si) : k_end
    ln = lines{k};
    if contains(ln, 'Coupled Cluster theory'),          cc_kind = 'CCSD';  continue; end
    if contains(ln, 'Quadratic Configuration Interaction'), cc_kind = 'QCISD'; continue; end

    tok = regexp(ln, 'EUMP2\s*=\s*([-\d.DdEe+]+)', 'tokens', 'once');
    if ~isempty(tok), MP2 = dnum(tok{1}); continue; end
    tok = regexp(ln, 'EUMP3\s*=\s*([-\d.DdEe+]+)', 'tokens', 'once');
    if ~isempty(tok), MP3 = dnum(tok{1}); continue; end
    tok = regexp(ln, 'UMP4\((D|DQ|SDQ|SDTQ)\)\s*=\s*([-\d.DdEe+]+)', 'tokens', 'once');
    if ~isempty(tok)
        switch tok{1}
            case 'D',    MP4D    = dnum(tok{2});
            case 'DQ',   MP4DQ   = dnum(tok{2});
            case 'SDQ',  MP4SDQ  = dnum(tok{2});
            case 'SDTQ', MP4SDTQ = dnum(tok{2});
        end
        continue
    end
    tok = regexp(ln, 'Wavefunction amplitudes converged\.\s+E\(Corr\)\s*=\s*([-\d.]+)', 'tokens', 'once');
    if ~isempty(tok)
        if strcmp(cc_kind, 'QCISD'), QCISD = str2double(tok{1});
        else,                         CCSD  = str2double(tok{1}); end
        continue
    end
    tok = regexp(ln, '^\s*CCSD\(T\)\s*=\s*([-\d.DdEe+]+)', 'tokens', 'once');
    if ~isempty(tok), CCSD_T = dnum(tok{1}); continue; end
    tok = regexp(ln, '^\s*QCISD\(T\)\s*=\s*([-\d.DdEe+]+)', 'tokens', 'once');
    if ~isempty(tok), QCISD_T = dnum(tok{1}); continue; end
end

% Best electronic energy of the ground state for this step
best = {'CCSD(T)', CCSD_T; 'QCISD(T)', QCISD_T; 'CCSD', CCSD; 'QCISD', QCISD; ...
        'MP4SDTQ', MP4SDTQ; 'MP4SDQ', MP4SDQ; 'MP3', MP3; 'MP2', MP2; 'SCF', SCF};
bi = find(~isnan(cell2mat(best(:,2))), 1);
E_elec        = best{bi,2};
E_elec_method = best{bi,1};

% -------------------------------------------------------------------------
% Thermochemistry (last occurrence — identical format to G16)
% -------------------------------------------------------------------------
ZPE_corr = NaN; U_corr = NaN; H_corr = NaN; G_corr = NaN;
E0 = NaN; H_tot = NaN; G_tot = NaN;
ZPE_kJ = NaN; T = NaN; P_atm = NaN;

for k = 1:numel(lines)
    ln = lines{k};

    tok = regexp(ln, 'Temperature\s+([\d.]+)\s+Kelvin', 'tokens', 'once');
    if ~isempty(tok), T = str2double(tok{1}); end

    tok = regexp(ln, 'Pressure\s+([\d.]+)', 'tokens', 'once');
    if ~isempty(tok), P_atm = str2double(tok{1}); end

    tok = regexp(ln, 'Zero-point vibrational energy\s+([\d.]+)\s+\(Joules', 'tokens', 'once');
    if ~isempty(tok), ZPE_kJ = str2double(tok{1}) / 1000; end

    tok = regexp(ln, 'Zero-point correction=\s+([-\d.]+)', 'tokens', 'once');
    if ~isempty(tok), ZPE_corr = str2double(tok{1}); end

    tok = regexp(ln, 'Thermal correction to Energy=\s+([-\d.]+)', 'tokens', 'once');
    if ~isempty(tok), U_corr = str2double(tok{1}); end

    tok = regexp(ln, 'Thermal correction to Enthalpy=\s+([-\d.]+)', 'tokens', 'once');
    if ~isempty(tok), H_corr = str2double(tok{1}); end

    tok = regexp(ln, 'Thermal correction to Gibbs Free Energy=\s+([-\d.]+)', 'tokens', 'once');
    if ~isempty(tok), G_corr = str2double(tok{1}); end

    tok = regexp(ln, 'Sum of electronic and zero-point Energies=\s+([-\d.]+)', 'tokens', 'once');
    if ~isempty(tok), E0 = str2double(tok{1}); end

    tok = regexp(ln, 'Sum of electronic and thermal Enthalpies=\s+([-\d.]+)', 'tokens', 'once');
    if ~isempty(tok), H_tot = str2double(tok{1}); end

    tok = regexp(ln, 'Sum of electronic and thermal Free Energies=\s+([-\d.]+)', 'tokens', 'once');
    if ~isempty(tok), G_tot = str2double(tok{1}); end
end

ha2kJ = 2625.4996;
has_thermo = ~isnan(ZPE_corr);
S_JmolK = NaN;
if has_thermo && ~isnan(T) && T > 0 && ~isnan(H_tot) && ~isnan(G_tot)
    S_JmolK = (H_tot - G_tot) / T * ha2kJ * 1000;
end

en.SCF        = SCF;
en.method     = method;
en.MP2        = MP2;
en.MP3        = MP3;
en.MP4D       = MP4D;
en.MP4DQ      = MP4DQ;
en.MP4SDQ     = MP4SDQ;
en.MP4SDTQ    = MP4SDTQ;
en.CCSD       = CCSD;
en.CCSD_T     = CCSD_T;
en.QCISD      = QCISD;
en.QCISD_T    = QCISD_T;
en.E_elec        = E_elec;
en.E_elec_method = E_elec_method;
en.ZPE_corr   = ZPE_corr;
en.U_corr     = U_corr;
en.H_corr     = H_corr;
en.G_corr     = G_corr;
en.E0         = E0;
en.H          = H_tot;
en.G          = G_tot;
en.S_JmolK    = S_JmolK;
en.ZPE_kJ     = ZPE_kJ;
en.T          = T;
en.P          = P_atm;
en.has_thermo = has_thermo;
en.G_kJ       = G_tot * ha2kJ;
en.H_kJ       = H_tot * ha2kJ;
en.filename   = filename;

fprintf('\n── G09_energy: %s ──\n', filename);
fprintf('  Method : %s\n', method);
fprintf('  SCF    : %+.8f  Ha\n', SCF);
post = {'MP2', MP2; 'MP3', MP3; 'MP4SDQ', MP4SDQ; 'MP4SDTQ', MP4SDTQ; ...
        'QCISD', QCISD; 'QCISD(T)', QCISD_T; 'CCSD', CCSD; 'CCSD(T)', CCSD_T};
for ip = 1:size(post,1)
    if ~isnan(post{ip,2})
        fprintf('  %-7s: %+.8f  Ha\n', post{ip,1}, post{ip,2});
    end
end
if has_thermo
    fprintf('  ZPE    : %+.8f  Ha  (%.2f kJ/mol)\n', ZPE_corr, ZPE_kJ);
    fprintf('  H      : %+.8f  Ha\n', H_tot);
    fprintf('  G      : %+.8f  Ha\n', G_tot);
    fprintf('  S      :  %.4f  J/(mol·K)\n', S_JmolK);
    fprintf('  T = %.2f K,  P = %.5f atm\n', T, P_atm);
end
fprintf('\n');

end  % G09_energy
