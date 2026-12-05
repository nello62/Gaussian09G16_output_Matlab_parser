import math

import G16parser as g16


def test_energy_basic(sample_out):
    en = g16.g16_energy(sample_out)
    assert en.SCF < 0  # Hartree SCF energies are negative for real molecules
    assert en.filename == sample_out
    assert math.isnan(en.MP2) and en.E_elec_method == "SCF"  # DFT-only sample: no post-HF
    if en.has_thermo:
        assert en.E0 > en.SCF  # SCF + (positive) ZPE correction
        assert not math.isnan(en.G_kJ)


def test_energy_post_hf(tmp_path):
    """MP2/MP3/MP4/CCSD(T) block built from real Gaussian 16 text patterns."""
    f = tmp_path / "mp_cc.log"
    f.write_text(
        " Entering Link 1 = C:\\G16W\\l1.exe PID=      1.\n"
        " SCF Done:  E(RHF) =  -76.0239842650     A.U. after   10 cycles\n"
        " E2 =    -0.2026193661D+00 EUMP2 =    -0.76226584631D+02\n"
        " E3=       -0.52842312D-02        EUMP3=      -0.76231868D+02\n"
        " E4(SDQ)=  -0.65234D-02             UMP4(SDQ)=  -0.76238391D+02\n"
        " E4(SDTQ)= -0.71234D-02             UMP4(SDTQ)= -0.76239091D+02\n"
        " Coupled Cluster theory\n"
        " Wavefunction amplitudes converged. E(Corr)=     -76.24680123\n"
        " CCSD(T)= -0.76246912345D+02\n"
        " Normal termination of Gaussian 16 at Mon Nov 02 21:56:49 2026.\n"
    )
    en = g16.g16_energy(str(f))
    assert math.isclose(en.MP2, -76.226584631, abs_tol=1e-9)
    assert math.isclose(en.MP3, -76.231868, abs_tol=1e-9)
    assert math.isclose(en.MP4SDQ, -76.238391, abs_tol=1e-9)
    assert math.isclose(en.MP4SDTQ, -76.239091, abs_tol=1e-9)
    assert math.isclose(en.CCSD, -76.24680123, abs_tol=1e-9)
    assert math.isclose(en.CCSD_T, -76.246912345, abs_tol=1e-9)
    assert en.E_elec_method == "CCSD(T)"
    assert math.isclose(en.E_elec, en.CCSD_T, abs_tol=1e-9)


def test_energy_post_hf_multistep(tmp_path):
    """--Link1-- file: step 1 is MP2-only, step 2 is QCISD(T); 'step' must
    isolate each job's own post-HF energies, not leak across steps."""
    f = tmp_path / "qcisd_multistep.log"
    f.write_text(
        " Entering Link 1 = C:\\G16W\\l1.exe PID=      1.\n"
        " SCF Done:  E(RHF) =  -76.0239842650     A.U. after   10 cycles\n"
        " E2 =    -0.2026193661D+00 EUMP2 =    -0.76226584631D+02\n"
        " Normal termination of Gaussian 16 at Mon Nov 02 21:56:49 2026.\n"
        " Entering Link 1 = C:\\G16W\\l1.exe PID=      2.\n"
        " SCF Done:  E(RHF) =  -76.0239842650     A.U. after   10 cycles\n"
        " E2 =    -0.2026193661D+00 EUMP2 =    -0.76226584631D+02\n"
        " Quadratic Configuration Interaction\n"
        " Wavefunction amplitudes converged. E(Corr)=     -76.25012345\n"
        " QCISD(T)= -0.76256789012D+02\n"
        " Normal termination of Gaussian 16 at Mon Nov 02 22:10:12 2026.\n"
    )
    en1 = g16.g16_energy(str(f), step=1)
    assert math.isnan(en1.QCISD) and en1.E_elec_method == "MP2"
    en2 = g16.g16_energy(str(f), step=2)
    assert math.isclose(en2.QCISD_T, -76.256789012, abs_tol=1e-9)
    assert en2.E_elec_method == "QCISD(T)"
    en_last = g16.g16_energy(str(f))
    assert en_last.E_elec_method == "QCISD(T)"  # default step='last'


def test_dipole_polar_basic(sample_out):
    dp = g16.g16_dipole_polar(sample_out)
    assert dp.mu_tot >= 0
    assert dp.mu_units


def test_orbital_energies_basic(sample_out):
    oe = g16.g16_orbital_energies(sample_out)
    assert oe.HOMO < oe.LUMO
    assert oe.gap > 0
    assert oe.gap_eV > 0
    assert oe.HOMO_eV < oe.LUMO_eV


def test_convergence_runs_without_error(sample_out):
    cv = g16.g16_convergence(sample_out)
    assert cv.Nsteps >= 0
    assert cv.filename == sample_out
    if cv.Nsteps > 0:
        assert len(cv.MaxForce) == cv.Nsteps
