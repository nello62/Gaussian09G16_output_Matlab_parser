# Gaussian09G16_output_Matlab_parser

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21302268.svg)](https://doi.org/10.5281/zenodo.21302268)
[![G16parser tests](https://github.com/nello62/Gaussian09G16_output_Matlab_parser/actions/workflows/python-tests.yml/badge.svg)](https://github.com/nello62/Gaussian09G16_output_Matlab_parser/actions/workflows/python-tests.yml)
[![MATLAB](https://img.shields.io/badge/MATLAB-R2023a-brightgreen.svg)](https://www.mathworks.com/products/matlab.html)

MATLAB toolbox for parsing and visualising **Gaussian 09** and **Gaussian 16**
output files (`.out` / `.log` / `.fchk`) — molecular structure, energies,
charges, dipole moment and polarisability, vibrational normal modes, IR/Raman
spectra, orbital energies, and more.

The toolbox ships as two parallel, independent packages — **`G09/`** and
**`G16/`** — because the two Gaussian versions differ in output formatting.
Function names, signatures, and output struct fields are kept identical
between the two (`G09_xxx` / `G16_xxx`), so switching between a G09 and a G16
project only means changing which folder is on your MATLAB path.

Because the two formats differ, every data-extraction function checks the
file it reads against the Gaussian version it expects, and prints a
non-blocking warning if they do not match (e.g. calling `G16_energy` on a
Gaussian 09 file) — using the wrong toolbox can otherwise silently misparse
the file (e.g. polarisability coming back as `NaN`) rather than raising an
obvious error.

## Installation

```matlab
addpath('/path/to/Gaussian09G16_output_Matlab_parser/G09')   % for Gaussian 09 files
addpath('/path/to/Gaussian09G16_output_Matlab_parser/G16')   % for Gaussian 16 files
```

Add only the folder matching your files' Gaussian version (or both — the
`G09_*`/`G16_*` name prefixes never collide).

## Quick start

```matlab
mol = G16_structure('molecule.out');           % geometry
G16_draw_molecule(mol, 'ShowAxes', true);       % 3D CPK render

ch = G16_charges('molecule.out', 'ShowDipole', true);   % Mulliken/APT charges + dipole arrow

oe = G16_orbital_energies('molecule.out');      % HOMO/LUMO and full MO spectrum
G16_draw_orbital(oe);                           % energy-level diagram with HOMO-LUMO gap

nm = G16_nmodes('molecule.out');
G16_modeViewer('molecule.out');                 % interactive vibrational-mode browser

T = G16_read_all('molecule.out');               % everything above in one call
```

Every extraction function also prints a formatted summary to the command
window, and returns a struct so results can be used programmatically.

`read_all` reads the output file from disk only **once** and reuses the
parsed lines across every sub-function (via their shared `'Lines'`
parameter), instead of each one re-opening and re-parsing the file.

## Function reference

Run `G09_list()` / `G16_list()` at any time for the exact, up-to-date list
installed on your machine (returns a `table`, filterable by description).

### Data extraction

| Function | Description |
|---|---|
| `G_read_input` *(shared, no G09_/G16_ prefix)* | Reads a Gaussian **input** file (`.gjf`/`.com`/`.in`): link0 commands, route, title, charge/multiplicity, and starting geometry — output struct is compatible with `draw_molecule`/`get_bond_length` |
| `structure` | Molecular geometry (symbols, xyz, atom count) |
| `energy` | SCF energy and thermochemistry (ZPE, H, G, S, ...); also reads post-HF correlation energies (MP2-MP4, CCSD/CCSD(T), QCISD/QCISD(T)) when present, with the best available ground-state electronic energy in `E_elec` |
| `charges` | Mulliken/APT atomic charges, optional dipole moment overlay |
| `dipole_polar` | Dipole moment and (static/dynamic) polarisability |
| `nmodes` | Vibrational normal-mode displacement vectors |
| `spectra` | IR and Raman spectra (stick + broadened) |
| `orbital_energies` | HOMO/LUMO and the full occupied/virtual MO spectrum |
| `convergence` | Geometry-optimisation convergence criteria per step |
| `charge_mult` | Molecular charge and spin multiplicity |
| `route` | Route section string |
| `available_data` | Lists which toolbox quantities are expected to be extractable from a file, by checking its route keywords (e.g. "no `freq` keyword → no nmodes/spectra/thermochemistry") — catches this before you hit an error or a NaN |
| `get_bond_length` | Bond-length table from covalent radii |
| `nbo_bonds` | Bond order (single/double/triple) from an actual Gaussian NBO analysis (`pop=nbo`), by counting bonding (BD) natural bond orbitals per atom pair |
| `gaussian_version` | Detects the Gaussian version/revision that produced the file (works on `.fchk` via a sibling `.log`/`.out`) |
| `read_all` | Runs the full extraction set in one call, reading the file only once |
| `batch_read_all` | Runs `read_all` (+ `orbital_energies`) over every `.log`/`.out` file in a folder and aggregates the key results into one summary table; per-file failures are recorded, not fatal |
| `fchk_read` | Reads a Gaussian formatted checkpoint (`.fchk`) file — works on both G09 and G16 `.fchk` files regardless of which toolbox folder is used, since the format does not depend on the Gaussian version; also reads post-HF energies (MP2-MP4, CIS, coupled-cluster/QCI) when present, with the best available ground-state energy in `ground_energy` (`total_energy` is the *state of interest*, which for TD/CIS/EOM-CCSD jobs is an excited state, not the ground state) |
| `charges_fchk` | Visualises charges from a `fchk_read` struct |
| `G_spectra_nm` *(shared, no G09_/G16_ prefix)* | Builds Lorentzian-broadened IR/Raman spectra directly from an `nm` struct (from `nmodes`, or the `.nm` field of `fchk_read`) — same parameters/output as `spectra`, without needing the source `.log`/`.out` file |
| `restart` | Generates a `.gjf` restart input file from an existing output file |
| `hyperpolar` *(G16 only)* | Dipole hyperpolarisability (Beta) |
| `tddft` *(G16 only)* | TD-DFT, CIS or EOM-CCSD excited states, with job-step selection in `--Link1--` chains (only the final "Excitation energies" block of each step is read, skipping EOM-CCSD's CIS initial guess and state-specific-PCM iterations) |
| `td_plot` *(G16 only)* | TD-DFT/CIS excited states with dominant orbital excitations (H/L labels), job selection in `--Link1--` chains, singlet/triplet separation, stick + Gaussian-broadened spectrum |
| `td_levels` *(G16 only)* | Kohn–Sham orbital-level diagram with arrows for the dominant excitations of selected states (companion to `td_plot`) |
| `scan_profile` | Reads a relaxed/constrained scan (one output file per point): coordinate (bond, angle or dihedral), SCF energy and `<S^2>`, with optional overlay series (e.g. broken-symmetry energies). Companion `plot_scan_profile` redraws the profile from the saved struct/file without re-reading the outputs. Also available from Python (`g16_scan_profile`/`g16_plot_scan_profile`) |
| `scan_excited` *(G16 only)* | Reads TD-DFT excited states (energy, wavelength, oscillator strength) along the same kind of scan, one file per point. Companion `plot_scan_excited` draws S0/Sn potential curves, vertical excitations or wavelengths, with an oscillator-strength panel |
| `irc_read` *(G16 only)* | Reads an IRC (intrinsic reaction coordinate) calculation point by point from a single output file, ordered reverse → TS → forward: geometry, energy, signed reaction coordinate and energy relative to the TS, for a stand-alone IRC job, one job of a `--Link1--` chain, or an IRC that stopped with an error. Also available from Python (`g16_irc_read`) |
| `split_link1_log` *(shared, no G09_/G16_ prefix; MATLAB R2019b+ required)* | Splits a `--Link1--` chained log into one log per job, named from `%chk` or from a field value in the title |

### Visualisation

| Function | Description |
|---|---|
| `draw_molecule` | 3D CPK ball-and-stick render, with optional Cartesian axes indicator; auto-detects double/triple bonds for C-C and C-O (C-N is always drawn single) |
| `draw_mode` | 3D structure with a vibrational mode's displacement arrows |
| `draw_orbital` | Orbital energy-level diagram, HOMO-LUMO transition arrow + gap |
| `animate_mode` | Exports an MP4 animation of a vibrational mode (oscillating structure, GaussView-style) |
| `modeViewer` | Interactive mode selector/browser window, sortable by mode number, IR, or Raman intensity, with an "Animate mode (MP4)..." button |

### Utility

| Function | Description |
|---|---|
| `list` | Lists every function in the toolbox with its one-line description |
| `write_report` | Writes a formatted text report (.txt) from a `read_all` struct |
| `read_lines` *(G09 only)* | Shared file-reading helper used internally |
| `check_gaussian_match` | Internal: warns if a file looks like the other Gaussian version (called automatically by every reading function) |

All Name-Value options, output struct fields, and examples are documented in
each function's own help text (`help G16_charges`, etc.).

### Rendering NBO-derived bond orders

`draw_molecule`'s bond-order guess is a geometric estimate (bond length
only, C-C/C-O pairs). For a real bond order derived from Gaussian's own
NBO analysis, feed `nbo_bonds`'s output into `draw_molecule`'s `'BondList'`
parameter — a `[Nbonds x 3]` matrix of `Atom1`, `Atom2`, `BondOrder`:

```matlab
mol = G16_structure('molecule_nbo.out');
bt  = G16_nbo_bonds('molecule_nbo.out');       % requires 'pop=nbo' in the source job

bond_list = [bt.Atom1, bt.Atom2, double(bt.BondOrder)];
G16_draw_molecule(mol, 'BondList', bond_list);
```

The rendered double/triple bonds then reflect the actual NBO bonding
(BD) orbital count instead of the length-based heuristic. `charges`
accepts the same `'BondList'` parameter, passed straight through to its
internal `draw_molecule` call, so the charge overlay renders on top of
the NBO-derived bonds too:

```matlab
G16_charges('molecule_nbo.out', 'BondList', bond_list, 'ShowDipole', true);
```

## Python port

A Python 3 port of the G16 toolbox lives in [`G16parser/`](G16parser/) —
data extraction, static matplotlib plots, and an interactive Tkinter
vibrational-mode viewer (`g16_mode_viewer`). Installable as a standard
package:

```bash
cd G16parser
pip install -e .
```

```python
import G16parser as g16

mol = g16.g16_structure('molecule.out')
g16.g16_draw_molecule(mol, show_axes=True)

T = g16.g16_read_all('molecule.out')   # everything in one call, single file read
```

See [`G16parser/README.md`](G16parser/README.md) for the full function
reference and [`G16parser/example.py`](G16parser/example.py) for a runnable
end-to-end example.

## Citation

If you use this toolbox in published work, please cite:

> S. Trusso, "G09/G16 Toolbox: MATLAB and Python libraries for parsing,
> analysing and visualising Gaussian 09/16 output files", *SoftwareX* **35**
> (2026) 103009. [doi:10.1016/j.softx.2026.103009](https://doi.org/10.1016/j.softx.2026.103009)

```bibtex
@article{Trusso2026SoftwareX,
  author  = {Trusso, S.},
  title   = {G09/G16 Toolbox: MATLAB and Python libraries for parsing, analysing and visualising Gaussian 09/16 output files},
  journal = {SoftwareX},
  volume  = {35},
  pages   = {103009},
  year    = {2026},
  doi     = {10.1016/j.softx.2026.103009}
}
```

## Scope and disclaimer

This toolbox is a research and productivity aid for parsing, analysing,
and visualising Gaussian 09/16 output — it is not a validated or
certified computational-chemistry package, and its results have not been
benchmarked beyond the test cases described in the reference manual. A
few functions rely on geometric or heuristic approximations rather than
a value read directly from Gaussian's own analysis — most notably,
`draw_molecule`'s double/triple-bond rendering is a bond-length estimate,
not an NBO-derived bond order (see [Rendering NBO-derived bond
orders](#rendering-nbo-derived-bond-orders) above for the accurate
alternative). Each such approximation, and its known limitations, is
documented in the function's own help text and in the manual. Please
independently verify any result before relying on it for a scientific
conclusion or publication, as you would with any third-party analysis
tool — this note is a scientific/methodological caveat, separate from
the legal warranty disclaimer in [`LICENSE`](LICENSE).

## License

See [`LICENSE`](LICENSE).
