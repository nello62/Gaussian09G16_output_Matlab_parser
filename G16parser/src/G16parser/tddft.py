import math
import os
import re

import numpy as np

from ._common import Struct, read_lines

_STATE_RE = re.compile(
    r"Excited State\s+(\d+):\s+(\S+)\s+([\d.]+)\s+eV\s+([\d.]+)\s+nm\s+"
    r"f=([\d.]+)(?:\s+<S\*\*2>=([\d.]+))?"
)
_EXC_RE = re.compile(r"^\s*(\d+)\s*->\s*(\d+)\s+(-?[\d.]+)")
_DEEXC_RE = re.compile(r"^\s*(\d+)\s*<-\s*(\d+)\s+(-?[\d.]+)")
_BLOCK_HEADER_RE = re.compile(r"Excitation energies and oscillator strengths")
_TERM_RE = re.compile(r"Normal termination of Gaussian|Error termination")
_EOM_HEADER_RE = re.compile(r"^\s*Right Eigenvector")
_EOM_COLS_RE = re.compile(r"^\s*I\s+SymI")
_EOM_ROW_RE = re.compile(r"^\s*(\d+)\s+\d+\s+(\d+)\s+\d+\s+(-?[\d.]+)\s*$")


def g16_tddft(filename, nstates=math.inf, plot=False, fwhm_ev=0.30, step="all", lines=None):
    """Extracts excited states (TD-DFT, CIS, EOM-CCSD) from a Gaussian 16 .out/.log file.

    Parameters
    ----------
    filename : str
    nstates : int, optional — load the first N states only (default: all)
    plot : bool — also generate a UV-Vis plot (default False)
    fwhm_ev : float — Gaussian broadening FWHM in eV (default 0.30)
    step : 'all' (default) | int | sequence of int — restrict to the
        states of one or more --Link1-- job steps (see .step). Only the
        final "Excitation energies" block of each step is read: the CIS
        initial guess printed by EOM-CCSD and the intermediate
        iterations of state-specific PCM (ExternalIteration) are skipped.
    lines : list[str], optional

    Returns
    -------
    td : Struct — n, mult, eV, nm, f, S2 (np.ndarray), trans (list of
        (Ncontrib,3) np.ndarray: [MO_from, MO_to, coeff], MO_to<0 for
        de-excitation; EOM-CCSD: right-eigenvector alpha singles
        amplitudes [I, A, value]), step (np.ndarray, the --Link1-- job
        step each state belongs to), is_EOM (np.ndarray[bool]), Nstates,
        has_S2, x_nm, eps_cont, FWHM_eV, filename.
    """
    if lines is None:
        lines = read_lines(filename)
    n = len(lines)

    st_n, st_mult, st_eV, st_nm, st_f, st_S2, st_trans = [], [], [], [], [], [], []
    st_block, st_eom = [], []

    # Gaussian may print several "Excitation energies and oscillator
    # strengths" blocks per job step: e.g. EOM-CCSD prints the CIS initial
    # guess first, state-specific PCM (ExternalIteration) prints one block
    # per iteration. Every block is tagged with its --Link1-- step; only
    # the LAST block of each step (the final result) is kept below.
    blk = 0        # current block index
    blk_step = []  # step of each block
    step_id = 1    # current job step (incremented at each termination)

    k = 0
    while k < n:
        ln = lines[k]

        if _TERM_RE.search(ln):
            step_id += 1
            k += 1
            continue
        if _BLOCK_HEADER_RE.search(ln):
            blk += 1
            blk_step.append(step_id)
            k += 1
            continue

        m = _STATE_RE.search(ln)
        if m:
            sn = int(m.group(1))
            if sn > nstates:
                k += 1
                continue

            st_n.append(sn)
            st_mult.append(m.group(2))
            st_eV.append(float(m.group(3)))
            st_nm.append(float(m.group(4)))
            st_f.append(float(m.group(5)))
            st_S2.append(float(m.group(6)) if m.group(6) else math.nan)

            if blk == 0:   # states printed without a block header
                blk = 1
                blk_step.append(step_id)
            st_block.append(blk)
            is_eom = False

            trans_block = []
            k += 1
            while k < n:
                ln2 = lines[k]
                # EOM-CCSD prints amplitude tables instead of "i -> a"
                # lines:
                #  Right Eigenvector
                #  Alpha Singles Amplitudes
                #      I    SymI    A    SymA    Value
                #     19      1    41      1    0.504118
                # Only the right-eigenvector alpha singles are kept
                # (closed shell: beta = alpha), stored as [I, A, value].
                if _EOM_HEADER_RE.match(ln2):
                    is_eom = True
                    k += 1
                    while k < n and not _EOM_COLS_RE.match(lines[k]):
                        k += 1
                    k += 1
                    while k < n:
                        m_amp = _EOM_ROW_RE.match(lines[k])
                        if not m_amp:
                            break
                        trans_block.append((int(m_amp.group(1)), int(m_amp.group(2)), float(m_amp.group(3))))
                        k += 1
                    break

                m_ex = _EXC_RE.match(ln2)
                m_de = _DEEXC_RE.match(ln2)
                if m_ex:
                    trans_block.append((int(m_ex.group(1)), int(m_ex.group(2)), float(m_ex.group(3))))
                    k += 1
                elif m_de:
                    trans_block.append((int(m_de.group(1)), -int(m_de.group(2)), float(m_de.group(3))))
                    k += 1
                else:
                    break
            st_trans.append(np.array(trans_block) if trans_block else np.zeros((0, 3)))
            st_eom.append(is_eom)
            continue

        k += 1

    st_block = np.array(st_block)
    blk_step = np.array(blk_step)
    st_step = blk_step[st_block - 1] if len(st_block) else np.array([], dtype=int)

    # Keep only the final block of each step, then apply the 'step' selection
    keep = np.zeros(len(st_n), dtype=bool)
    for s_id in np.unique(st_step):
        last_blk = st_block[st_step == s_id].max()
        keep |= (st_block == last_blk)
    if step != "all":
        step_set = {step} if isinstance(step, (int, np.integer)) else set(step)
        keep &= np.isin(st_step, list(step_set))

    st_n = list(np.array(st_n)[keep])
    st_mult = list(np.array(st_mult)[keep])
    st_eV = list(np.array(st_eV)[keep])
    st_nm = list(np.array(st_nm)[keep])
    st_f = list(np.array(st_f)[keep])
    st_S2 = list(np.array(st_S2)[keep])
    st_trans = [t for t, kp in zip(st_trans, keep) if kp]
    st_step = st_step[keep]
    st_eom = np.array(st_eom)[keep] if len(st_eom) else np.array([], dtype=bool)

    nstates_found = len(st_n)
    if nstates_found == 0:
        raise ValueError(f"g16_tddft: no excited states found in {filename}\n"
                          f"(check that the job uses TD-DFT)")

    st_eV = np.array(st_eV)
    st_f = np.array(st_f)
    st_S2 = np.array(st_S2)

    x_nm = np.arange(100, 1001, 1, dtype=float)
    x_eV_grid = 1239.84193 / x_nm
    sigma_eV = fwhm_ev / (2 * math.sqrt(2 * math.log(2)))

    eps_cont = np.zeros_like(x_nm)
    for s in range(nstates_found):
        if st_f[s] > 0:
            eps_cont += st_f[s] * np.exp(-(x_eV_grid - st_eV[s]) ** 2 / (2 * sigma_eV ** 2))

    td = Struct(
        n=np.array(st_n), mult=st_mult, eV=st_eV, nm=np.array(st_nm), f=st_f, S2=st_S2,
        trans=st_trans, step=np.array(st_step), is_EOM=np.array(st_eom, dtype=bool),
        Nstates=nstates_found, has_S2=not np.all(np.isnan(st_S2)),
        x_nm=x_nm, eps_cont=eps_cont, FWHM_eV=fwhm_ev, filename=filename,
    )

    print(f"\n── g16_tddft: {filename} ──")
    print(f"  {nstates_found} excited states read" + (" (EOM-CCSD)" if np.any(td.is_EOM) else ""))
    print(f"  {'Step':<4}  {'State':<6}  {'Mult':<14}  {'eV':>8}  {'nm':>8}  {'f':>8}")
    print(f"  {'-'*58}")
    for s in range(min(nstates_found, 20)):
        print(f"  {td.step[s]:<4d}  {td.n[s]:<6d}  {td.mult[s]:<14}  {td.eV[s]:8.4f}  {td.nm[s]:8.2f}  {td.f[s]:8.4f}")
    if nstates_found > 20:
        print(f"  ... ({nstates_found} states total)")
    print()

    if plot:
        _plot_tddft(td)

    return td


def _plot_tddft(td):
    import matplotlib.pyplot as plt

    fname = os.path.splitext(os.path.basename(td.filename))[0]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    fig.canvas.manager.set_window_title(fname)

    for s in range(td.Nstates):
        if td.f[s] > 0:
            ax.plot([td.nm[s], td.nm[s]], [0, td.f[s]], color=(0.70, 0.70, 0.70), linewidth=0.9)

    f_max = td.f.max()
    eps_max = td.eps_cont.max()
    scale = f_max / eps_max if eps_max > 0 else 1.0
    ax.plot(td.x_nm, td.eps_cont * scale, color=(0.15, 0.45, 0.80), linewidth=1.5,
            label=f"Gaussian FWHM={td.FWHM_eV:.2f} eV")

    ax.set_xlabel("Wavelength (nm)", fontsize=10)
    ax.set_ylabel("Oscillator strength  f", fontsize=10)
    ax.set_title(fname, fontsize=11)
    ax.legend(loc="upper right", frameon=False)
    ax.set_xlim(200, td.nm.max() * 1.15)

    fig.tight_layout()
    plt.show()
