"""Predefined solar patterns against the numbers printed in the papers."""

import numpy as np
import pytest

from pysme.abund import Abund

# Lodders (2003), Table 1, recommended; Asplund et al. (2021), Table 2, photosphere
PRINTED = {
    "lodders2003": {
        "Mo": 1.96,
        "Ru": 1.82,
        "Ba": 2.18,
        "La": 1.18,
        "Pr": 0.78,
        "Eu": 0.52,
        "Au": 0.83,
        "Pb": 2.05,
        "Th": 0.09,
        "U": -0.49,
    },
    "asplund2021": {"Ba": 2.27, "Tm": 0.11},
}


@pytest.mark.parametrize("name", PRINTED)
def test_values_are_assigned_to_the_right_element(name):
    abund = Abund(monh=0, pattern=name)
    for elem, value in PRINTED[name].items():
        assert abund.pattern[elem] == pytest.approx(value), elem


@pytest.mark.parametrize("elem", ["Tc", "Pm"])
def test_lodders2003_has_no_value_for_unstable_elements(elem):
    assert np.isnan(Abund(monh=0, pattern="lodders2003").pattern[elem])
