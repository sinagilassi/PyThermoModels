import pytest

from pyThermoModels.activity.pitzer.utils import (
    classify_species_str_,
    extract_charge_,
)


@pytest.mark.parametrize(
    "species_id, charge",
    [
        ("Na{+}-aq", 1),
        ("Cl{-}-aq", -1),
        ("Mg{2+}", 2),
        ("Mg{+2}", 2),
        ("SO4{2-}-aq", -2),
        ("SO4{-2}", -2),
        ("Na{1}", 1),
        ("CO2-aq", 0),
        ("X{}", 0),
    ],
)
def test_extract_charge(species_id, charge):
    assert extract_charge_(species_id) == charge


def test_classify_species_str_by_charge():
    assert classify_species_str_(["Mg{2+}", "SO4{2-}", "CO2"]) == {
        "cations": ["Mg{2+}"],
        "anions": ["SO4{2-}"],
        "neutrals": ["CO2"],
    }
