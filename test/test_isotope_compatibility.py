"""Compare real-window spectra with a same-machine, independent PySME build."""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pysme.atmosphere.krzfile import KrzFile
from pysme.linelist.vald import ValdFile
from pysme.sme import SME_Structure
from pysme.synthesize import Synthesizer

from .conftest import skipif_smelib

pytestmark = skipif_smelib
DATA = Path(__file__).parent
CASES = ("molecular", "stellar", "long_stellar", "hydrogen", "legacy")


def reference_case(case, directory):
    if case == "legacy":
        return SME_Structure.load(str(directory / "legacy.sme"))
    filename, lower, upper = {
        "molecular": ("extract_all.lin", 5000., 5002.),
        "stellar": ("extract_stellar.lin", 5000., 5005.),
        "long_stellar": ("halpha_window_cdr_union.lin", 6560., 6565.),
        "hydrogen": ("testcase1.lin", 6550., 6575.),
    }[case]
    lines = ValdFile(str(DATA / filename))
    if case == "molecular":
        mask = (lines.wlcent <= upper) & np.isin(lines.species, ["CN 1", "Fe 1"])
        lines = lines[np.flatnonzero(mask)]
        # No CO transition is supplied in this VALD fixture.
        co = dict(species="CO 1", wlcent=5001., excit=.5, gflog=-1., gamrad=7.,
                  gamqst=-6., gamvw=-7.5, atom_number=0., ionization=1.)
        lines._lines = pd.concat([lines._lines, pd.DataFrame([co])], ignore_index=True)
    sme = SME_Structure()
    sme.atmo = KrzFile(str(DATA / "testatmo1.krz"))
    sme.atmo.method = "embedded"
    sme.teff, sme.logg = sme.atmo.teff, sme.atmo.logg
    sme.linelist = lines
    sme.wave = [np.linspace(lower, upper, 501)]
    sme.wint = [np.asarray(sme.wave[0]).copy()]
    return sme


def spectrum(sme):
    out = Synthesizer().synthesize_spectrum(sme)
    return np.stack([out.wave[0], out.synth[0], out.cont[0]])


def write_oracle(directory):
    """Run only with the archived baseline package and its independent bridge."""
    import pysme
    from pysme.smelib import _smelib
    assert Path(pysme.__file__).resolve().is_relative_to(directory / "baseline/src")
    assert Path(_smelib.__file__).resolve().is_relative_to(directory / "baseline-native")
    reference_case("stellar", directory).save(str(directory / "legacy.sme"))
    for case in CASES:
        np.save(directory / f"{case}.npy", spectrum(reference_case(case, directory)))


@pytest.mark.parametrize("case", CASES)
def test_independent_baseline(case):
    path = os.environ.get("PYSME_ISOTOPE_ORACLE")
    if path is None:
        pytest.skip("Requires same-platform df45df7 spectra from write_oracle")
    directory = Path(path)
    expected = np.load(directory / f"{case}.npy")
    sme = reference_case(case, directory)
    assert sme.isotopes is None
    actual = spectrum(sme)
    assert actual.dtype == expected.dtype and actual.tobytes() == expected.tobytes()
    if case in ("stellar", "legacy"):
        from pysme.isotopes import IsotopeMixture
        sme = reference_case(case, directory)
        sme.isotopes = IsotopeMixture()
        assert spectrum(sme).tobytes() == expected.tobytes()
