import numpy as np
import pytest

from pysme.cwrapper import get_typenames
from pysme.nlte import DirectAccessFile
from pysme.persistence import toBaseType
from test.conftest import skipif_smelib


@skipif_smelib
@pytest.mark.parametrize(
    ("value", "expected"),
    [
        ("a", "unicode"),
        (np.str_("a"), "unicode"),
        (np.array(["a"]), "unicode"),
        (1.0, "double"),
        (1, "int"),
    ],
)
def test_get_typenames_numpy_compatibility(value, expected):
    assert get_typenames(value) == expected


def test_to_base_type_numpy_string():
    assert toBaseType(np.str_("a")) == "a"


def test_to_base_type_unknown_object_falls_through():
    value = object()

    assert toBaseType(value) is value


@pytest.mark.parametrize(
    ("dtype", "expected"),
    [("i8", 14), ("O", 11), (np.dtype("<f8"), 5)],
)
def test_nlte_get_typecode_keeps_effective_mapping(dtype, expected):
    assert DirectAccessFile.get_typecode(dtype) == expected
