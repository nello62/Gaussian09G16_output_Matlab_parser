import math

import G16parser as g16


def test_hyperpolar_does_not_crash(sample_out):
    hp = g16.g16_hyperpolar(sample_out)
    assert hp.filename == sample_out
    # data may or may not be present in a given sample file; either way it
    # must not raise, and beta_vec must be a float (possibly NaN)
    assert isinstance(hp.beta0.beta_vec, float)
    if hp.beta0.tensor is not None:  # sample file has real Beta(0;0,0) data
        assert not math.isnan(hp.beta0.beta_vec)
        assert hp.beta0.beta_vec >= 0
        # par_z ("|| (z)", with a space in Gaussian's own label -- unlike
        # every other label here) previously stayed NaN unconditionally:
        # the label-matching regex silently failed on the embedded space
        # and the line was skipped. perp_z ("_|_(z)", no space) always
        # parsed fine, so this asymmetry is exactly what to watch for.
        assert not math.isnan(hp.beta0.par_z)
        assert not math.isnan(hp.beta0.perp_z)


def test_tddft_absent_or_valid(sample_out):
    try:
        td = g16.g16_tddft(sample_out)
    except ValueError:
        return  # sample file has no TD-DFT excited states: acceptable
    assert len(td.eV) > 0
    assert (td.eV > 0).all()


def test_hyperpolar_invalid_units_raises(sample_out):
    try:
        g16.g16_hyperpolar(sample_out, units="bogus")
        assert False, "expected ValueError"
    except ValueError:
        pass


def test_tddft_eom_ccsd_multistep(tmp_path):
    """Step 1: plain TD-DFT (2 states). Step 2: EOM-CCSD, which prints a
    CIS initial-guess block first, then the converged block with
    'Right Eigenvector' amplitude tables instead of 'i -> a' lines -- only
    the final block of each step must be kept."""
    f = tmp_path / "eom.log"
    f.write_text(
        " Entering Link 1 = C:\\G16W\\l1.exe PID=      1.\n"
        " Excitation energies and oscillator strengths:\n\n"
        " Excited State   1:      Singlet-A      4.5661 eV  271.52 nm  f=0.1234  <S**2>=0.000\n"
        "      20 -> 21         0.69832\n"
        " Excited State   2:      Singlet-A      5.1203 eV  242.21 nm  f=0.0456  <S**2>=0.000\n"
        "      20 -> 22         0.65432\n"
        " Normal termination of Gaussian 16 at Mon Nov 02 21:56:49 2026.\n"
        " Entering Link 1 = C:\\G16W\\l1.exe PID=      2.\n"
        " Excitation energies and oscillator strengths:\n\n"
        " Excited State   1:      Singlet-A      4.4000 eV  281.78 nm  f=0.1000  <S**2>=0.000\n"
        "      20 -> 21         0.68000\n"
        " Excited State   2:      Singlet-A      5.0000 eV  248.00 nm  f=0.0400  <S**2>=0.000\n"
        "      20 -> 22         0.64000\n"
        " Excitation energies and oscillator strengths:\n\n"
        " Excited State   1:      Singlet-A      4.4521 eV  278.45 nm  f=0.1055\n"
        " Right Eigenvector\n"
        " Alpha Singles Amplitudes\n"
        "      I    SymI    A    SymA    Value\n"
        "     19      1    41      1    0.504118\n"
        "     18      1    41      1   -0.023456\n"
        " Excited State   2:      Singlet-A      5.0456 eV  245.78 nm  f=0.0398\n"
        " Right Eigenvector\n"
        " Alpha Singles Amplitudes\n"
        "      I    SymI    A    SymA    Value\n"
        "     19      1    42      1    0.489213\n"
        " Normal termination of Gaussian 16 at Mon Nov 02 22:30:00 2026.\n"
    )
    td = g16.g16_tddft(str(f))
    assert td.Nstates == 4
    assert list(td.step) == [1, 1, 2, 2]
    assert list(td.is_EOM) == [False, False, True, True]
    assert td.eV.tolist() == [4.5661, 5.1203, 4.4521, 5.0456]
    import numpy as np
    np.testing.assert_allclose(td.trans[2], [[19, 41, 0.504118], [18, 41, -0.023456]])

    td_step1 = g16.g16_tddft(str(f), step=1)
    assert td_step1.Nstates == 2
    assert list(td_step1.step) == [1, 1]
