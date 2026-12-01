"""Energy profile of a relaxed/constrained scan (Python port of
G16_scan_profile.m and G16_plot_scan_profile.m).

Phase 1, g16_scan_profile: reads one output file per scan point and
returns (optionally saves) a Struct with the coordinate, the SCF energy
and <S^2> of each point. Phase 2, g16_plot_scan_profile: draws the
profile from the Struct or from the saved file, without reading the
output files again.
"""
import contextlib
import glob
import io
import json
import math
import os
import re
import warnings
from datetime import datetime

import numpy as np
import pandas as pd

from ._common import Struct, read_lines
from .energy import g16_energy
from .structure import g16_structure

_S2_RE = re.compile(r"S\*\*2 before annihilation\s+([\d.]+)")

_UNITS = {
    "kj/mol": (2625.4996, "kJ/mol"), "kjmol": (2625.4996, "kJ/mol"), "kj": (2625.4996, "kJ/mol"),
    "kcal/mol": (627.5095, "kcal/mol"), "kcalmol": (627.5095, "kcal/mol"), "kcal": (627.5095, "kcal/mol"),
    "ev": (27.211386, "eV"),
    "cm-1": (219474.63, "cm^{-1}"), "cm^-1": (219474.63, "cm^{-1}"), "cm^{-1}": (219474.63, "cm^{-1}"),
    "wavenumber": (219474.63, "cm^{-1}"),
    "hartree": (1.0, "Hartree"), "ha": (1.0, "Hartree"), "au": (1.0, "Hartree"), "a.u.": (1.0, "Hartree"),
}


def _energy_factor(units, fname):
    key = units.replace(" ", "").lower()
    if key not in _UNITS:
        raise ValueError(f'{fname}: unknown units "{units}".')
    return _UNITS[key]


def _reference_energy(ref, E, fname):
    if isinstance(ref, str):
        r = ref.lower()
        if r == "min":
            return float(np.nanmin(E))
        if r == "first":
            return float(E[0])
        if r == "last":
            return float(E[-1])
        raise ValueError(f'{fname}: unknown reference "{ref}".')
    if isinstance(ref, (list, tuple)) and len(ref) == 2:
        return float(ref[1])                      # ('Hartree', E0)
    if isinstance(ref, (int, np.integer)):
        return float(E[ref - 1])                  # 1-based point index
    raise ValueError(f"{fname}: invalid reference.")


def _file_list(files):
    """Pattern, folder or list of names -> list of paths."""
    if isinstance(files, (list, tuple)):
        return [str(f) for f in files]
    files = str(files)
    if os.path.isdir(files):
        fl = glob.glob(os.path.join(files, "*.log")) + glob.glob(os.path.join(files, "*.out"))
    else:
        fl = glob.glob(files)
    return sorted(f for f in fl if os.path.isfile(f))


def _dihedral(p1, p2, p3, p4):
    b1, b2, b3 = p2 - p1, p3 - p2, p4 - p3
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    return math.degrees(math.atan2(np.dot(np.cross(n1, n2), b2 / np.linalg.norm(b2)),
                                   np.dot(n1, n2)))


def _angle(p1, p2, p3):
    u, v = p1 - p2, p3 - p2
    return math.degrees(math.atan2(np.linalg.norm(np.cross(u, v)), np.dot(u, v)))


def _read_points(flist, atoms, ctype, absolute, fname):
    """Coordinate (last geometry), last SCF energy and last <S^2> of each file."""
    n = len(flist)
    coord = np.full(n, np.nan)
    E = np.full(n, np.nan)
    S2 = np.full(n, np.nan)
    method = []
    for k, fn in enumerate(flist):
        if not os.path.isfile(fn):
            raise FileNotFoundError(f"{fname}: file not found: {fn}")
        lines = read_lines(fn)
        raw = "\n".join(lines)
        if "Normal termination" not in raw:
            warnings.warn(f'{fn}: no "Normal termination" found.')
        mol = g16_structure(fn, lines=lines)
        with contextlib.redirect_stdout(io.StringIO()):     # quiet
            en = g16_energy(fn, lines=lines)
        if max(atoms) > mol.xyz.shape[0]:
            raise ValueError(f"{fname}: atom index {max(atoms)} exceeds "
                             f"Natoms = {mol.xyz.shape[0]} in {fn}.")
        X = mol.xyz[np.asarray(atoms) - 1]
        if ctype == "distance":
            coord[k] = np.linalg.norm(X[0] - X[1])
        elif ctype == "angle":
            coord[k] = _angle(*X)
        else:
            phi = _dihedral(*X)
            coord[k] = abs(phi) if absolute else phi
        E[k] = en.SCF
        method.append(en.method)
        # <S^2>: 0 for restricted closed-shell (RHF/RKS), value before
        # annihilation for unrestricted jobs, NaN otherwise (e.g. ROHF)
        m = en.method.upper()
        if m.startswith("U"):
            s2 = _S2_RE.findall(raw)
            if s2:
                S2[k] = float(s2[-1])
        elif m.startswith("R") and not m.startswith("RO"):
            S2[k] = 0.0
    return coord, E, method, S2


def g16_scan_profile(files, atoms, overlay=(), overlay_labels=(), units="kJ/mol",
                     reference="min", absolute=True, sort="none", save_as="",
                     verbose=True, plot=False):
    """Reads a scan: geometric coordinate, SCF energy and <S^2> (phase 1 of 2).

    Reads a series of Gaussian 09/16 output files, one per point of a
    relaxed/constrained scan; on the LAST geometry of each file measures
    the internal coordinate defined by ``atoms`` and takes the LAST SCF
    energy and <S^2>. The returned Struct (optionally saved with
    ``save_as``) is turned into a figure by g16_plot_scan_profile, so the
    figure can be changed without reading the output files again.

    Parameters
    ----------
    files : str | list[str]
        Wildcard pattern (e.g. 'scan_CNNC_*.log'), folder (all *.log and
        *.out files in it), or list of file names.
    atoms : sequence of 2, 3 or 4 int
        1-based atom indices: bond length i-j (Angstrom), angle i-j-k or
        dihedral i-j-k-l (degrees).
    overlay : str | list[str], optional
        Additional series at (some of) the same points, e.g. broken-symmetry
        unrestricted energies: a pattern/folder or a list of them (one
        series each). The same atoms and energy reference are used.
    overlay_labels : list[str], optional
        Labels of the overlay series (default: method and folder name).
    units : str
        Units of the relative energies .dE: 'kJ/mol' (default), 'kcal/mol',
        'eV', 'cm-1', 'Hartree'.
    reference : 'min' (default) | 'first' | 'last' | int (1-based point
        index) | ('Hartree', E0) — zero of the relative energy.
    absolute : bool
        True (default): dihedral as |phi| in 0..180; False: signed.
    sort : 'none' (default, file-name order) | 'ascend' | 'descend'
        (by the coordinate).
    save_as : str, optional
        .json file where the Struct is saved (read back by
        g16_plot_scan_profile).
    verbose : bool
        Print the table (default True).
    plot : bool
        Shortcut for g16_plot_scan_profile(scan) with default settings.

    Returns
    -------
    scan : Struct with fields coord, coordType, coordLabel, atoms, E_SCF,
        E_ref, dE, units, S2, method, files, iMin, iMax (1-based, as in
        MATLAB), absolute, overlay (list of Struct with coord, E_SCF, dE,
        S2, method, files, label), created, table (pandas.DataFrame).

    Notes
    -----
    The last geometry and the last "SCF Done" of each file are used; for
    Opt + --Link1-- TD jobs (Geom=AllCheck) both coincide with those of
    the optimization. For Stable=Opt jobs the last "SCF Done" is that of
    the stable (e.g. broken-symmetry) solution. Files without "Normal
    termination" are flagged with a warning and kept.
    """
    fname = "g16_scan_profile"
    atoms = [int(a) for a in np.ravel(atoms)]
    if len(atoms) not in (2, 3, 4):
        raise ValueError(f"{fname}: atoms must contain 2, 3 or 4 indices.")
    fac, ulab = _energy_factor(units, fname)

    flist = _file_list(files)
    if not flist:
        raise FileNotFoundError(f"{fname}: no files found.")
    ctype = {2: "distance", 3: "angle", 4: "dihedral"}[len(atoms)]
    coord, E, method, S2 = _read_points(flist, atoms, ctype, absolute, fname)

    s = sort.lower()
    if s == "ascend":
        idx = np.argsort(coord, kind="stable")
    elif s == "descend":
        idx = np.argsort(-coord, kind="stable")
    elif s == "none":
        idx = np.arange(len(flist))
    else:
        raise ValueError(f"{fname}: sort must be 'ascend', 'descend' or 'none'.")
    coord, E, S2 = coord[idx], E[idx], S2[idx]
    method = [method[i] for i in idx]
    flist = [flist[i] for i in idx]

    E0 = _reference_energy(reference, E, fname)
    dE = (E - E0) * fac
    clab = {"distance": "d({}-{}) / A", "angle": "angle({}-{}-{}) / deg",
            "dihedral": "dihedral({}-{}-{}-{}) / deg"}[ctype].format(*atoms)

    scan = Struct(coord=coord, coordType=ctype, coordLabel=clab, atoms=atoms,
                  E_SCF=E, E_ref=E0, dE=dE, units=ulab, S2=S2, method=method,
                  files=flist, iMin=int(np.nanargmin(E)) + 1, iMax=int(np.nanargmax(E)) + 1,
                  absolute=bool(absolute), overlay=[])

    if isinstance(overlay, str):
        overlay = [overlay]
    for j, pat in enumerate(overlay):
        fl = _file_list(pat)
        if not fl:
            warnings.warn(f'{fname}: no files found for overlay "{pat}".')
            continue
        c, e, m, s2 = _read_points(fl, atoms, ctype, absolute, fname)
        ii = np.argsort(c, kind="stable")
        c, e, s2 = c[ii], e[ii], s2[ii]
        m = [m[i] for i in ii]
        fl = [fl[i] for i in ii]
        if j < len(overlay_labels):
            lab = overlay_labels[j]
        else:
            lab = f"{m[0]} ({os.path.basename(os.path.dirname(os.path.abspath(fl[0])))})"
        scan.overlay.append(Struct(coord=c, E_SCF=e, dE=(e - E0) * fac, S2=s2,
                                   method=m, files=fl, label=lab))
    scan.created = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    scan.table = pd.DataFrame({"File": [os.path.basename(f) for f in flist],
                               "Coord": coord, "E_SCF_Hartree": E, "dE": dE, "S2": S2})

    if verbose:
        u = ulab.replace("^{-1}", "-1")
        head = f"{'file':28s} {clab:>22s} {'E_SCF (Hartree)':>16s} {('dE (' + u + ')'):>14s} {'<S^2>':>8s}"
        print("\n" + head)
        for k, f in enumerate(flist):
            tag = "  <- min" if k + 1 == scan.iMin else ("  <- max" if k + 1 == scan.iMax else "")
            print(f"{os.path.basename(f):28s} {coord[k]:22.3f} {E[k]:16.8f} "
                  f"{dE[k]:14.2f} {S2[k]:8.4f}{tag}")
        for o in scan.overlay:
            print(f"\nOverlay: {o.label}\n" + head)
            for k, f in enumerate(o.files):
                print(f"{os.path.basename(f):28s} {o.coord[k]:22.3f} {o.E_SCF[k]:16.8f} "
                      f"{o.dE[k]:14.2f} {o.S2[k]:8.4f}")
        print()

    if save_as:
        _save_scan(scan, save_as)
        if verbose:
            print(f"Saved to {save_as}\n")
    if plot:
        g16_plot_scan_profile(scan)
    return scan


# ---------------------------------------------------------------------------
# Saving / loading (JSON: portable and human-readable)
# ---------------------------------------------------------------------------
def _to_jsonable(v):
    if isinstance(v, Struct):
        return {k: _to_jsonable(x) for k, x in vars(v).items() if k != "table"}
    if isinstance(v, np.ndarray):
        return [None if (isinstance(x, float) and math.isnan(x)) else x for x in v.tolist()]
    if isinstance(v, (list, tuple)):
        return [_to_jsonable(x) for x in v]
    if isinstance(v, (np.floating, float)):
        return None if math.isnan(float(v)) else float(v)
    if isinstance(v, np.integer):
        return int(v)
    return v


def _save_scan(scan, fn):
    if not fn.lower().endswith(".json"):
        raise ValueError("g16_scan_profile: save_as must be a .json file.")
    with open(fn, "w", encoding="utf-8") as f:
        json.dump(_to_jsonable(scan), f, indent=1)


def _arr(x):
    return np.array([np.nan if v is None else v for v in x], dtype=float)


def _load_scan(fn):
    with open(fn, "r", encoding="utf-8") as f:
        d = json.load(f)
    for k in ("coord", "E_SCF", "dE", "S2"):
        d[k] = _arr(d[k])
    ov = []
    for o in d.get("overlay", []):
        for k in ("coord", "E_SCF", "dE", "S2"):
            o[k] = _arr(o[k])
        ov.append(Struct(**o))
    d["overlay"] = ov
    return Struct(**d)


# ---------------------------------------------------------------------------
# Phase 2: plot
# ---------------------------------------------------------------------------
_DEF_COLS = [(0, 0.447, 0.741), (0.85, 0.33, 0.10), (0.47, 0.67, 0.19),
             (0.49, 0.18, 0.56), (0.30, 0.75, 0.93), (0.64, 0.08, 0.18)]
_DEF_MKS = ["o", "s", "D", "^", "v", ">"]


def g16_plot_scan_profile(scan, units=None, reference="stored", overlay=True,
                          mark_max=True, show_s2=False, labels=(), xlabel=None,
                          ylabel="", title="", xlim=None, ylim=None, shade=None,
                          shade_label="", colors=None, markers=None, linewidth=1.5,
                          markersize=6, fontsize=12, legend=True,
                          legend_location="best", ax=None, save_as="", dpi=600):
    """Plots an energy profile read by g16_scan_profile (phase 2 of 2).

    Parameters
    ----------
    scan : Struct returned by g16_scan_profile, or the .json file saved
        with its save_as option.
    units : str, optional — energy units (default: those stored in scan).
    reference : 'stored' (default) | 'min' | 'first' | 'last' | int
        (1-based) | ('Hartree', E0).
    overlay : bool | list[int] — show all (True), none (False), or the
        listed (1-based) overlay series.
    mark_max : bool — star on the highest point of the main series.
    show_s2 : bool — annotate overlay points with <S^2>.
    labels : list[str] — legend labels [main, overlay1, ...].
    xlabel, ylabel, title, xlim, ylim : axis settings.
    shade : (x1, x2), optional — interval to shade (e.g. unstable region).
    shade_label : str — text written in the shaded interval.
    colors, markers, linewidth, markersize, fontsize : appearance.
    legend : bool; legend_location : str.
    ax : matplotlib Axes to draw into (default: new figure).
    save_as : str — .pdf, .png, .svg, .eps (vector for pdf/svg/eps).
    dpi : int — resolution of raster export (default 600).

    Returns
    -------
    h : Struct with fig, ax, main, overlay, max, shade, legend.
    """
    import matplotlib.pyplot as plt

    fname = "g16_plot_scan_profile"
    if isinstance(scan, (str, os.PathLike)):
        scan = _load_scan(str(scan))
    if not hasattr(scan, "E_SCF") or not hasattr(scan, "coord"):
        raise ValueError(f"{fname}: input is not a g16_scan_profile Struct.")
    fac, ulab = _energy_factor(units or scan.units, fname)
    E = np.asarray(scan.E_SCF, dtype=float)
    if isinstance(reference, str) and reference.lower() == "stored":
        E0 = getattr(scan, "E_ref", float(np.nanmin(E)))
    else:
        E0 = _reference_energy(reference, E, fname)

    x = np.asarray(scan.coord, dtype=float)
    y = (E - E0) * fac
    ii = np.argsort(x, kind="stable")
    xs, ys = x[ii], y[ii]

    ovl = list(getattr(scan, "overlay", []) or [])
    if overlay is True:
        sel = list(range(len(ovl)))
    elif overlay is False:
        sel = []
    else:
        sel = [j - 1 for j in overlay if 1 <= j <= len(ovl)]
    ov = [ovl[j] for j in sel]

    meth = getattr(scan, "method", None)
    labs = [f"{meth[0]} (scan)" if meth else "scan"] + [o.label for o in ov]
    for j, lab in enumerate(labels[:len(labs)]):
        labs[j] = lab

    cols = colors or _DEF_COLS
    mks = markers or _DEF_MKS

    def col(j):
        return cols[j % len(cols)]

    def mk(j):
        return mks[j % len(mks)]

    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 4.5))
    else:
        fig = ax.figure
    h = Struct(fig=fig, ax=ax, shade=None, max=None, legend=None, overlay=[])

    if shade is not None:
        h.shade = ax.axvspan(shade[0], shade[1], color=(0.92, 0.92, 0.92), zorder=0, lw=0)

    h.main, = ax.plot(xs, ys, "-" + mk(0), color=col(0), mfc=col(0), lw=linewidth,
                      ms=markersize, label=labs[0])
    for j, o in enumerate(ov):
        c = col(j + 1)
        yo = (np.asarray(o.E_SCF, dtype=float) - E0) * fac
        ln, = ax.plot(o.coord, yo, "--" + mk(j + 1), color=c, mfc=c, lw=0.8 * linewidth,
                      ms=markersize + 1, label=labs[j + 1])
        h.overlay.append(ln)
        if show_s2:
            for xk, yk, sk in zip(o.coord, yo, o.S2):
                if np.isfinite(sk):
                    ax.annotate(f"{sk:.2f}", (xk, yk), xytext=(4, -4),
                                textcoords="offset points", color=c,
                                fontsize=fontsize - 3, va="top")
    if mark_max:
        im = int(np.nanargmax(ys))
        h.max, = ax.plot(xs[im], ys[im], "*", ms=2.3 * markersize, mfc=(0.93, 0.69, 0.13),
                         mec="k", zorder=5)

    ax.grid(True)
    ax.tick_params(labelsize=fontsize)
    ax.set_xlabel(xlabel or getattr(scan, "coordLabel", ""), fontsize=fontsize)
    u = ulab.replace("cm^{-1}", "cm$^{-1}$")
    ax.set_ylabel(ylabel or rf"$\Delta E_{{\rm SCF}}$ ({u})", fontsize=fontsize)
    if title:
        ax.set_title(title, fontsize=fontsize)
    if xlim is not None:
        ax.set_xlim(xlim)
    elif getattr(scan, "coordType", "") == "dihedral" and getattr(scan, "absolute", True):
        ax.set_xlim(0, 180)
        ax.set_xticks(range(0, 181, 30))
    if ylim is not None:
        ax.set_ylim(ylim)
    if shade is not None and shade_label:
        yl = ax.get_ylim()
        if ylim is None:                     # headroom for the label
            yl = (yl[0], yl[1] + 0.10 * (yl[1] - yl[0]))
            ax.set_ylim(yl)
        ax.text(np.mean(shade), yl[1] - 0.03 * (yl[1] - yl[0]), shade_label,
                ha="center", va="top", fontsize=fontsize - 3, color=(0.35, 0.35, 0.35))
    if legend and ov:
        h.legend = ax.legend(loc=legend_location, fontsize=fontsize - 2)

    if save_as:
        ext = os.path.splitext(save_as)[1].lower()
        if ext in (".pdf", ".svg", ".eps"):
            fig.savefig(save_as, bbox_inches="tight")
        else:
            fig.savefig(save_as, dpi=dpi, bbox_inches="tight")
    return h
