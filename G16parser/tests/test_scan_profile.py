import json
import math

import numpy as np
import pytest

import G16parser as g16

HDR = """ Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
"""


def _write_log(path, phi_deg, energy, method="RB3LYP", s2=None, normal=True):
    """Minimal Gaussian-like output: H-C-C-H with dihedral phi, one SCF energy."""
    p = math.radians(phi_deg)
    xyz = [(0.0, 1.0, 0.0), (0.0, 0.0, 0.0), (1.5, 0.0, 0.0),
           (1.5, math.cos(p), math.sin(p))]
    z = [1, 6, 6, 1]
    rows = "".join(f"{i + 1:7d}{z[i]:11d}{0:12d}{x:16.6f}{y:12.6f}{zz:12.6f}\n"
                   for i, (x, y, zz) in enumerate(xyz))
    txt = HDR + rows + " ---------------------------------------------------------------------\n"
    txt += f" SCF Done:  E({method}) =  {energy:.9f}     A.U. after   10 cycles\n"
    if s2 is not None:
        txt += f" S**2 before annihilation     {s2:.4f},   after     0.4000\n"
    if normal:
        txt += " Normal termination of Gaussian 16 at Mon Dec  1 12:00:00 2026.\n"
    path.write_text(txt)


@pytest.fixture
def scan_dir(tmp_path):
    for phi, e in [(180, -1.000), (90, -0.950), (0, -0.980)]:
        _write_log(tmp_path / f"scan_{phi:03d}.log", phi, e)
    (tmp_path / "bs").mkdir()
    _write_log(tmp_path / "bs" / "bs_090.log", 90, -0.970, method="UB3LYP", s2=1.04)
    return tmp_path


def test_reads_coordinate_energy_and_s2(scan_dir):
    s = g16.g16_scan_profile(str(scan_dir / "scan_*.log"), [1, 2, 3, 4],
                             units="Hartree", reference="min", sort="descend",
                             overlay=str(scan_dir / "bs" / "*.log"), verbose=False)
    assert np.allclose(s.coord, [180, 90, 0])
    assert s.coordType == "dihedral"
    assert np.allclose(s.dE, [0.0, 0.050, 0.020])
    assert np.allclose(s.S2, 0.0)
    assert s.iMin == 1 and s.iMax == 2
    o = s.overlay[0]
    assert np.allclose(o.coord, [90]) and np.allclose(o.dE, [0.030])
    assert np.isclose(o.S2[0], 1.04)
    assert o.label == "UB3LYP (bs)"


def test_units_reference_and_other_coordinates(scan_dir):
    s = g16.g16_scan_profile(str(scan_dir), [1, 2, 3, 4], units="kcal/mol",
                             reference="first", sort="ascend", verbose=False)
    assert np.allclose(s.coord, [0, 90, 180])
    assert np.isclose(s.dE[0], 0.0) and np.isclose(s.dE[2], -0.020 * 627.5095)
    d = g16.g16_scan_profile(str(scan_dir / "scan_*.log"), [2, 3], verbose=False)
    assert np.allclose(d.coord, 1.5) and d.coordType == "distance"
    a = g16.g16_scan_profile(str(scan_dir / "scan_*.log"), [1, 2, 3], verbose=False)
    assert np.allclose(a.coord, 90.0) and a.coordType == "angle"


def test_signed_dihedral(tmp_path):
    _write_log(tmp_path / "m.log", -60, -1.0)
    s = g16.g16_scan_profile(str(tmp_path / "m.log"), [1, 2, 3, 4], absolute=False,
                             verbose=False)
    assert np.isclose(s.coord[0], -60.0)


def test_missing_termination_warns(tmp_path):
    _write_log(tmp_path / "x.log", 180, -1.0, normal=False)
    with pytest.warns(UserWarning, match="Normal termination"):
        g16.g16_scan_profile([str(tmp_path / "x.log")], [1, 2, 3, 4], verbose=False)


def test_save_load_and_plot(scan_dir, tmp_path):
    fn = str(tmp_path / "scan.json")
    s = g16.g16_scan_profile(str(scan_dir / "scan_*.log"), [1, 2, 3, 4],
                             overlay=str(scan_dir / "bs"), save_as=fn, verbose=False)
    d = json.load(open(fn))
    assert d["units"] == "kJ/mol" and len(d["overlay"]) == 1
    h = g16.g16_plot_scan_profile(fn, units="eV", shade=(60, 120), shade_label="unstable",
                                  show_s2=True, save_as=str(tmp_path / "scan.png"))
    x, y = h.main.get_data()
    assert np.allclose(x, [0, 90, 180])
    assert np.isclose(y.max(), 0.050 * 27.211386)
    assert len(h.overlay) == 1 and h.legend is not None
    assert (tmp_path / "scan.png").exists()
    h2 = g16.g16_plot_scan_profile(s, overlay=False, reference="first")
    assert h2.overlay == [] and h2.legend is None


def test_errors(tmp_path):
    with pytest.raises(FileNotFoundError):
        g16.g16_scan_profile(str(tmp_path / "none_*.log"), [1, 2], verbose=False)
    with pytest.raises(ValueError):
        g16.g16_scan_profile(str(tmp_path / "none_*.log"), [1], verbose=False)
