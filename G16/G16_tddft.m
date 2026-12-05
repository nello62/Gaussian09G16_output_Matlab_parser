function td = G16_tddft(filename, varargin)
% G16_TDDFT  Extracts excited states (TD-DFT, CIS, EOM-CCSD) from a Gaussian 16 .out/.log file.
%
%   td = G16_TDDFT(filename)
%   td = G16_TDDFT(filename, 'nstates', N)     % load the first N states only
%   td = G16_TDDFT(filename, 'step', 2)        % only the 2nd --Link1-- job step
%   td = G16_TDDFT(filename, 'plot', true)     % also generate UV-Vis plot
%   td = G16_TDDFT(filename, 'FWHM_eV', 0.3)  % broadening FWHM (eV)
%
%   Only the final "Excitation energies" block of each job step is read:
%   the CIS initial guess printed by EOM-CCSD and the intermediate
%   iterations of state-specific PCM (ExternalIteration) are skipped.
%   'step' = 'all' (default) returns the states of every step, one after
%   the other (see .step); an integer (or vector) selects those steps.
%   Note: for state-specific PCM steps the printed states refer to the
%   last iteration (solvent equilibrated with the excited state); the
%   vertical absorption energy is E("After PCM corrections") - E(ground).
%
%   OUTPUT  struct td with fields:
%       .n           [Nstates×1]    excited state index (1, 2, ...)
%       .mult        {Nstates×1}    multiplicity label ('Singlet-A', 'Triplet-B',...)
%       .eV          [Nstates×1]    excitation energy (eV)
%       .nm          [Nstates×1]    excitation wavelength (nm)
%       .f           [Nstates×1]    oscillator strength (dimensionless)
%       .S2          [Nstates×1]    <S²> expectation value (0 for pure singlets)
%       .trans       {Nstates×1}    cell array: each entry is [Ncontrib×3]
%                                   columns: [MO_from, MO_to, coeff]
%                                   MO_to < 0 for de-excitation (←)
%                                   EOM-CCSD: right-eigenvector alpha singles
%                                   amplitudes [I, A, value]
%       .step        [Nstates×1]    --Link1-- job step the state belongs to
%       .is_EOM      [Nstates×1]    true for EOM-CCSD states
%       .Nstates     int            total number of excited states loaded
%       .has_S2      logical        true if <S²> values were found
%       .x_nm        [901×1]        wavelength grid in nm (100–1000 nm)
%       .eps_cont    [901×1]        Gaussian-broadened UV-Vis spectrum (arb. units)
%       .FWHM_eV     double         FWHM used for Gaussian broadening (eV)
%       .filename    char           source file path
%
%   Typical usage:
%       td = G16_tddft('violacein_td.out');
%       plot(td.x_nm, td.eps_cont)
%
%       % transition stem plot
%       stem(td.nm, td.f)
%
%       % transitions of the 2nd state
%       td.trans{2}   % [from, to, coeff]
%
%   Author: Sebastiano Trusso, CNR - Istituto per i Processi Chimico-Fisici (IPCF), Messina, Italy
%   Email: sebastiano.trusso@cnr.it
%   Developed with the assistance of an AI coding tool (Claude, Anthropic), under the author's supervision and review.

% -------------------------------------------------------------------------
% Parse input arguments
% -------------------------------------------------------------------------
p = inputParser;
addRequired(p,  'filename',  @ischar);
addParameter(p, 'nstates',   Inf,   @isnumeric);
addParameter(p, 'plot',      false, @islogical);
addParameter(p, 'FWHM_eV',  0.30,  @isnumeric);
addParameter(p, 'step',     'all', @(x) (ischar(x) && strcmpi(x,'all')) || isnumeric(x));
parse(p, filename, varargin{:});

nstates_max = p.Results.nstates;
step_req    = p.Results.step;
do_plot     = p.Results.plot;
FWHM_eV     = p.Results.FWHM_eV;

% -------------------------------------------------------------------------
% Read file
% -------------------------------------------------------------------------
if ~isfile(filename)
    error('G16_tddft: file not found: %s', filename);
end
fid  = fopen(filename,'r');
raw  = fread(fid,'*char')';
fclose(fid);
lines = strsplit(raw, newline);
G16_check_gaussian_match(lines, filename);
N = numel(lines);

% -------------------------------------------------------------------------
% Parsing stati eccitati
% -------------------------------------------------------------------------
% Formato:
%  Excited State   1:      Singlet-A      2.5661 eV  483.26 nm  f=0.0012  <S**2>=0.000
%       85 -> 86         0.69832
%       84 -> 86        -0.11234
%       85 <- 86         0.05123      (de-eccitazione, segno flip su to)

st_n    = [];
st_mult = {};
st_eV   = [];
st_nm   = [];
st_f    = [];
st_S2   = [];
st_trans = {};
st_block = [];
st_eom   = [];

% Gaussian may print several "Excitation energies and oscillator strengths"
% blocks per job step: e.g. EOM-CCSD prints the CIS initial guess first,
% state-specific PCM (ExternalIteration) prints one block per iteration.
% Every block is tagged with its --Link1-- step; only the LAST block of
% each step (the final result) is kept below.
blk       = 0;      % current block index
blk_step  = [];     % step of each block
step_id   = 1;      % current job step (incremented at each termination)

k = 1;
while k <= N
    ln = lines{k};

    if contains(ln, 'Normal termination of Gaussian') || contains(ln, 'Error termination')
        step_id = step_id + 1;
        k = k+1; continue
    end
    if contains(ln, 'Excitation energies and oscillator strengths')
        blk = blk + 1;
        blk_step(blk) = step_id;    %#ok<AGROW>
        k = k+1; continue
    end

    % ── "Excited State N: ..." header line
    % NOTE: <S**2>= used to be captured as a trailing optional group
    % (?:...)? tacked onto this same pattern, but MATLAB's regexp engine
    % silently drops a trailing optional capture group even when it
    % matches (confirmed with 'tokens','once', plain 'tokens', and
    % 'names' — all three drop it). Extracting it with its own
    % independent regexp below is the reliable fix.
    tok = regexp(ln, ...
        'Excited State\s+(\d+):\s+(\S+)\s+([\d.]+)\s+eV\s+([\d.]+)\s+nm\s+f=([\d.]+)', ...
        'tokens', 'once');

    if ~isempty(tok)
        sn   = str2double(tok{1});
        if sn > nstates_max
            k = k+1; continue
        end

        st_n(end+1)    = sn;                          %#ok<AGROW>
        st_mult{end+1} = tok{2};                      %#ok<AGROW>
        st_eV(end+1)   = str2double(tok{3});          %#ok<AGROW>
        st_nm(end+1)   = str2double(tok{4});          %#ok<AGROW>
        st_f(end+1)    = str2double(tok{5});          %#ok<AGROW>
        tokS2 = regexp(ln, '<S\*\*2>=([\d.]+)', 'tokens', 'once');
        if ~isempty(tokS2)
            st_S2(end+1) = str2double(tokS2{1});      %#ok<AGROW>
        else
            st_S2(end+1) = NaN;                       %#ok<AGROW>
        end

        if blk == 0                 % states printed without a block header
            blk = 1; blk_step(1) = step_id;
        end
        st_block(end+1) = blk;                        %#ok<AGROW>
        st_eom(end+1)   = false;                      %#ok<AGROW>

        % Read MO transition lines until a non-transition line is found
        trans_block = [];
        k = k+1;
        while k <= N
            ln2 = lines{k};
            % EOM-CCSD prints amplitude tables instead of "i -> a" lines:
            %  Right Eigenvector
            %  Alpha Singles Amplitudes
            %      I    SymI    A    SymA    Value
            %     19      1    41      1    0.504118
            % Only the right-eigenvector alpha singles are kept (closed
            % shell: beta = alpha), stored as [I, A, value].
            if ~isempty(regexp(ln2, '^\s*Right Eigenvector', 'once'))
                st_eom(end) = true;
                k = k+1;
                while k <= N && isempty(regexp(lines{k}, '^\s*I\s+SymI', 'once'))
                    k = k+1;
                end
                k = k+1;
                while k <= N
                    tk_amp = regexp(lines{k}, ...
                        '^\s*(\d+)\s+\d+\s+(\d+)\s+\d+\s+([-\d.]+)\s*$', 'tokens', 'once');
                    if isempty(tk_amp), break; end
                    trans_block(end+1,:) = str2double(tk_amp); %#ok<AGROW>
                    k = k+1;
                end
                break
            end
            % Transizione eccitante:  "  85 -> 86   0.69832"
            tk_ex = regexp(ln2, '^\s*(\d+)\s*->\s*(\d+)\s+([-\d.]+)', 'tokens', 'once');
            % De-eccitazione:         "  85 <- 86   0.05123"
            tk_de = regexp(ln2, '^\s*(\d+)\s*<-\s*(\d+)\s+([-\d.]+)', 'tokens', 'once');

            if ~isempty(tk_ex)
                from = str2double(tk_ex{1});
                to   = str2double(tk_ex{2});
                c    = str2double(tk_ex{3});
                trans_block(end+1,:) = [from, to, c]; %#ok<AGROW>
                k = k+1;
            elseif ~isempty(tk_de)
                from = str2double(tk_de{1});
                to   = -str2double(tk_de{2});   % negative = de-excitation
                c    = str2double(tk_de{3});
                trans_block(end+1,:) = [from, to, c]; %#ok<AGROW>
                k = k+1;
            else
                break   % end of transitions for this state
            end
        end
        st_trans{end+1} = trans_block;  %#ok<AGROW>
        continue
    end

    k = k+1;
end

% -------------------------------------------------------------------------
% Keep only the final block of each step, then apply the 'step' selection
% -------------------------------------------------------------------------
st_step = blk_step(st_block);
keep = false(size(st_n));
for s_id = unique(st_step)
    last_blk = max(st_block(st_step == s_id));
    keep = keep | (st_block == last_blk);
end
if isnumeric(step_req)
    keep = keep & ismember(st_step, step_req);
end
st_n = st_n(keep);  st_mult = st_mult(keep);  st_eV = st_eV(keep);
st_nm = st_nm(keep);  st_f = st_f(keep);  st_S2 = st_S2(keep);
st_trans = st_trans(keep);  st_step = st_step(keep);  st_eom = st_eom(keep);

% -------------------------------------------------------------------------
% Check
% -------------------------------------------------------------------------
Nstates = numel(st_n);
if Nstates == 0
    error('G16_tddft: no excited states found in %s\n(check that the job uses TD-DFT)', filename);
end

% -------------------------------------------------------------------------
% Spettro UV-Vis continuum (Gaussiana in energia, riportata su nm)
% -------------------------------------------------------------------------
% Wavelength grid from 100 to 1000 nm
x_nm   = (100 : 1 : 1000)';
x_eV_grid = 1239.84193 ./ x_nm;   % conversion nm -> eV (hc = 1239.84 eV·nm)

sigma_eV = FWHM_eV / (2*sqrt(2*log(2)));   % FWHM -> Gaussian sigma

eps_cont = zeros(size(x_nm));
for s = 1:Nstates
    if st_f(s) > 0
        eps_cont = eps_cont + st_f(s) * ...
            exp( -(x_eV_grid - st_eV(s)).^2 / (2*sigma_eV^2) );
    end
end

% -------------------------------------------------------------------------
% Output
% -------------------------------------------------------------------------
td.n         = st_n(:);
td.mult      = st_mult(:);
td.eV        = st_eV(:);
td.nm        = st_nm(:);
td.f         = st_f(:);
td.S2        = st_S2(:);
td.trans     = st_trans(:);
td.step      = st_step(:);
td.is_EOM    = logical(st_eom(:));
td.Nstates   = Nstates;
td.has_S2    = ~all(isnan(st_S2));
td.x_nm      = x_nm;
td.eps_cont  = eps_cont;
td.FWHM_eV   = FWHM_eV;
td.filename  = filename;

% -------------------------------------------------------------------------
% Print summary
% -------------------------------------------------------------------------
fprintf('\n── G16_tddft: %s ──\n', filename);
fprintf('  %d excited states read', Nstates);
if any(td.is_EOM), fprintf(' (EOM-CCSD)'); end
fprintf('\n');
fprintf('  %-4s  %-6s  %-14s  %8s  %8s  %8s\n', 'Step', 'State', 'Mult', 'eV', 'nm', 'f');
fprintf('  %s\n', repmat('-',1,58));
for s = 1:min(Nstates, 20)
    fprintf('  %-4d  %-6d  %-14s  %8.4f  %8.2f  %8.4f\n', ...
        td.step(s), td.n(s), td.mult{s}, td.eV(s), td.nm(s), td.f(s));
end
if Nstates > 20
    fprintf('  ... (%d states total)\n', Nstates);
end
fprintf('\n');

% -------------------------------------------------------------------------
% Plot optional
% -------------------------------------------------------------------------
if do_plot
    [~, fname] = fileparts(filename);

    fig = figure('Color','white','Name',fname,'NumberTitle','off');
    ax  = axes('Parent', fig);
    hold(ax, 'on');

    % stick f
    for s = 1:Nstates
        if td.f(s) > 0
            line(ax, [td.nm(s) td.nm(s)], [0, td.f(s)], ...
                 'Color', [0.70 0.70 0.70], 'LineWidth', 0.9, ...
                 'HandleVisibility', 'off');
        end
    end

    % continuum scaled to f_max
    f_max   = max(td.f);
    eps_max = max(td.eps_cont);
    if eps_max > 0
        scale = f_max / eps_max;
    else
        scale = 1;
    end
    plot(ax, td.x_nm, td.eps_cont * scale, ...
         'Color', [0.15 0.45 0.80], 'LineWidth', 1.5, ...
         'DisplayName', sprintf('Gaussiana FWHM=%.2f eV', FWHM_eV));

    set(ax, 'Box','on', 'XGrid','off', 'YGrid','off');
    xlabel(ax, 'Wavelength (nm)', 'FontSize',10);
    ylabel(ax, 'Oscillator strength  f', 'FontSize',10);
    title(ax,  strrep(fname,'_','\_'), 'FontSize',11, 'Interpreter','tex');
    legend(ax, 'show', 'Location','northeast', 'Box','off');
    xlim(ax, [200, max(td.nm)*1.15]);
end

end  % G16_tddft
