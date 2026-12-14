from dataclasses import asdict

import numpy as np
import pytest

from pyThermoModels.activity.pitzer import (
    Pitzer,
    PitzerBinaryParameters,
    build_binary_ion_molalities,
    calc_B_gamma,
    calc_B_phi,
    calc_f_gamma,
    calc_ionic_strength,
    calc_ln_gamma_mean_binary,
    calc_osmotic_coefficient_binary,
    validate_electroneutrality,
)


NACL = PitzerBinaryParameters(
    beta0=0.0765,
    beta1=0.2664,
    c_phi=0.00127,
    alpha1=2.0,
    A_phi=0.3915,
    b=1.2,
)


def _nacl_input(molality=1.0):
    return {
        "temperature": [298.15, "K"],
        "salt_molality": molality,
        "charges": [1, -1],
        "stoichiometry": [1, 1],
        "beta0": 0.0765,
        "beta1": 0.2664,
        "c_phi": 0.00127,
        "alpha": 2.0,
        "A_phi": 0.3915,
        "b": 1.2,
    }


def test_nacl_ionic_strength_equals_salt_molality():
    ion_molalities = build_binary_ion_molalities(1.0, 1, 1)

    assert calc_ionic_strength(ion_molalities, np.asarray([1, -1])) == pytest.approx(1.0)


def test_binary_state_requires_electroneutrality():
    validate_electroneutrality(np.asarray([1.0, 1.0]), np.asarray([1, -1]))

    with pytest.raises(ValueError, match="not electrically neutral"):
        validate_electroneutrality(np.asarray([1.0, 0.8]), np.asarray([1, -1]))


def test_nacl_1m_binary_equations_regression():
    phi = calc_osmotic_coefficient_binary(1.0, 1.0, 1, -1, 1, 1, NACL)
    ln_gamma = calc_ln_gamma_mean_binary(1.0, 1.0, 1, -1, 1, 1, NACL)

    assert phi == pytest.approx(0.9358687739996882, rel=1e-12, abs=1e-12)
    assert ln_gamma == pytest.approx(-0.4223446328193487, rel=1e-12, abs=1e-12)


def test_double_alpha_helpers_match_gibbs_model():
    # Synthetic MgSO4 coefficients from the OneNote two-alpha example.
    params = PitzerBinaryParameters(
        beta0=0.1, beta1=0.2, beta2=0.3, c_phi=0.00127,
        alpha1=1.4, alpha2=12.0,
    )
    molality = 0.25
    model_input = {
        **asdict(params),
        "temperature": [298.15, "K"],
        "salt_molality": molality,
        "charges": [2, -2],
        "stoichiometry": [1, 1],
    }

    _, details = Pitzer(["Mg+2", "SO4-2"]).cal(model_input)
    ionic_strength = details["ionic_strength"]
    assert ionic_strength == 1.0
    assert calc_osmotic_coefficient_binary(
        molality, ionic_strength, 2, -2, 1, 1, params
    ) == pytest.approx(details["osmotic_coefficient"], abs=1e-13, rel=1e-13)
    assert calc_ln_gamma_mean_binary(
        molality, ionic_strength, 2, -2, 1, 1, params
    ) == pytest.approx(details["ln_gamma_mean"], abs=1e-13, rel=1e-13)


@pytest.mark.parametrize("ionic_strength", [0.0, 1e-24])
def test_binary_interaction_dilute_limits(ionic_strength):
    params = PitzerBinaryParameters(
        beta0=0.1, beta1=0.2, beta2=0.3, c_phi=0.0,
        alpha1=1.4, alpha2=12.0,
    )

    assert calc_B_phi(ionic_strength, params) == pytest.approx(0.6, rel=1e-10)
    assert calc_B_gamma(ionic_strength, params) == pytest.approx(1.2, rel=1e-10)


def test_f_gamma_has_correct_debye_huckel_dilute_limit():
    ionic_strength = 1e-40
    expected = -3.0 * NACL.A_phi * ionic_strength**0.5
    assert calc_f_gamma(ionic_strength, NACL) == pytest.approx(
        expected, rel=1e-12, abs=0.0
    )


def test_zero_molality_returns_exact_ideal_limit():
    model = Pitzer(["Na+", "Cl-"])
    result, details = model.cal(_nacl_input(0.0))

    assert details["ionic_strength"] == 0.0
    assert details["osmotic_coefficient"] == 1.0
    assert details["ln_gamma_mean"] == 0.0
    assert result["value"] == 1.0
    assert details["water_activity"] == 1.0


def test_nacl_1m_model_regression():
    model = Pitzer(["Na+", "Cl-"])
    result, details = model.cal(_nacl_input())

    assert result["model"] == "PITZER"
    assert result["formulation"] == "binary_pitzer"
    assert result["value"] == pytest.approx(0.6555080908595792, rel=1e-12)
    assert details["ionic_strength"] == pytest.approx(1.0)
    assert details["osmotic_coefficient"] == pytest.approx(0.9358687739996882, rel=1e-12)
    assert details["water_activity"] == pytest.approx(0.9668423024271156, rel=1e-12)


def test_binary_multivalent_parameters_and_electroneutrality():
    model = Pitzer(["Mg+2", "SO4-2"])
    model_input = {**_nacl_input(), "charges": [2, -2]}
    with pytest.raises(ValueError, match="beta2 must be explicitly supplied"):
        model.cal(model_input)

    model_input.update(beta2=0.0, alpha1=2.0)
    result, _ = model.cal(model_input)
    assert result["formulation"] == "binary_pitzer"

    model_input = {**_nacl_input(), "stoichiometry": [1, 2]}
    with pytest.raises(ValueError, match="electro-neutral"):
        Pitzer(["Ca+2", "Cl-"]).cal(model_input)


def test_default_binary_supports_double_alpha():
    default = Pitzer(["Na+", "Cl-"])
    explicit = Pitzer(["Na+", "Cl-"], formulation="binary_pitzer")
    model_input = {**_nacl_input(), "beta2": 0.03, "alpha2": 12.0}

    assert default.formulation == "binary_pitzer"
    assert default.cal(model_input) == explicit.cal(model_input)
