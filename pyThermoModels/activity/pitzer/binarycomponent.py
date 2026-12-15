# import libs
from math import isfinite
from numbers import Real
from typing import Any

import numpy as np
# locals
from .binary import calc_water_activity
from .core import (
    build_binary_ion_molalities,
    calc_ionic_strength,
    calc_net_charge,
    validate_binary_electrolyte,
    validate_electroneutrality,
)
from .gibbs import (
    excess_gibbs_molal,
    gibbs_gradient
)
from .parameters import (
    PitzerBinaryParameters,
    PitzerMultiComponentBinaryParameters,
    PitzerParameterSet,
    _extract_pitzer_binary_parameters,
)

# SECTION: Utility functions


def _is_finite_integer(value: Any) -> bool:
    """Return whether a numeric input represents a finite, non-boolean integer."""
    return bool(isinstance(value, Real) and not isinstance(value, (bool, np.bool_))
                and isfinite(value) and value % 1 == 0)

# ! ::: Calculate binary electrolyte properties


def calculate_binary(
    model_input: dict[str, Any],
    components: list[str],
    formulation: str
) -> tuple[dict[str, Any], dict[str, Any]]:
    """
    Calculate binary electrolyte activity and solvent properties.

    Parameters
    ----------
    model_input : dict[str, Any]
        Dictionary containing the input parameters for the binary electrolyte calculation.
        Must include 'salt_molality', 'charges', and 'stoichiometry'.
    components : list[str]
        List of component names, typically [cation, anion].
    formulation : str
        The Pitzer formulation to use, e.g., 'binary_pitzer'.

    Returns
    -------
    tuple[dict[str, Any], dict[str, Any]]
        A tuple containing the calculated activity and solvent properties, and any additional metadata.

    Notes
    -----
    In model inputs, charges, stoichiometric are defined as a list/tuple containing cation and anion.
    """
    # SECTION: Build the validated binary ionic state.
    # ! salt molality [m]
    salt_molality = model_input.get("salt_molality")
    # check that salt molality is provided and valid
    if salt_molality is None:
        raise ValueError("salt_molality must be provided in model_input")

    # >>> set
    salt_molality = float(salt_molality)

    # ! charges [z]
    charges = model_input.get("charges")
    # check
    if (
        charges is None or
        not isinstance(charges, (list, tuple)) or
        len(charges) != 2
    ):
        raise ValueError(
            "charges must be provided as a list or tuple of length 2 in model_input"
        )
    if any(not _is_finite_integer(charge) for charge in charges):
        raise ValueError("charges must be finite integers")

    # >>> set
    charges = [int(charge) for charge in charges]

    # ! stoichiometry [nu]
    stoichiometry = model_input.get("stoichiometry")
    # check that stoichiometry is provided and valid
    if (
        stoichiometry is None or
        not isinstance(stoichiometry, (list, tuple)) or
        len(stoichiometry) != 2
    ):
        raise ValueError(
            "stoichiometry must be provided as a list or tuple of length 2 in model_input"
        )
    if any(not _is_finite_integer(nu) for nu in stoichiometry):
        raise ValueError("stoichiometry must contain finite integers")

    # >>> set
    stoichiometry = [int(nu) for nu in stoichiometry]

    # NOTE: validate and normalize the binary electrolyte composition (cation and anion)
    charges, stoichiometry = validate_binary_electrolyte(
        charges=charges,
        stoichiometry=stoichiometry,
    )

    # NOTE: build ion molalities for the binary electrolyte (cation and anion)
    ion_molalities = build_binary_ion_molalities(
        salt_molality=salt_molality,
        nu_cation=int(stoichiometry[0]),
        nu_anion=int(stoichiometry[1]),
    )

    # NOTE: validate electroneutrality and calculate ionic strength
    validate_electroneutrality(ion_molalities, charges)

    # NOTE: calculate ionic strength
    ionic_strength = calc_ionic_strength(ion_molalities, charges)

    # SECTION: Parameters are direct, caller-supplied values at this temperature.
    # Require explicit source-matched parameters for two multivalent ions.
    if np.all(np.abs(charges) > 1):
        for name in ("beta2", "alpha1"):
            if model_input.get(name) is None:
                raise ValueError(
                    f"{name} must be explicitly supplied for a binary "
                    "electrolyte containing two multivalent ions"
                )

    # NOTE: extract parameters
    params: PitzerBinaryParameters = _extract_pitzer_binary_parameters(
        model_input=model_input
    )

    # NOTE: resolve the Pitzer parameter set for the binary electrolyte
    resolved = PitzerParameterSet(
        A_phi=params.A_phi,
        b=params.b,
        binary={},
        theta={},
        psi_cc_a={},
        psi_c_aa={},
    )

    # NOTE: build the binary interaction parameters for the electrolyte
    binary = PitzerMultiComponentBinaryParameters(
        beta0=params.beta0,
        beta1=params.beta1,
        beta2=params.beta2,
        c_phi=params.c_phi,
        alpha1=params.alpha1,
        alpha2=params.alpha2,
    )

    # NOTE: assign the binary interaction parameters to the resolved parameter set
    terms = ([(0, 1, binary)], [], [], [], [])

    # SECTION: calculate activity coefficients and related properties
    if salt_molality == 0:
        phi, ln_gamma_mean, gibbs = 1.0, 0.0, 0.0
    else:
        # ! define the kernel function for excess Gibbs energy calculation
        def kernel(m): return excess_gibbs_molal(
            m,
            charges,
            resolved,
            terms
        )

        # ? compute the excess Gibbs energy
        gibbs = float(kernel(ion_molalities))

        # ? compute the derivatives of the excess Gibbs energy with respect to ion molalities
        derivatives = gibbs_gradient(kernel, ion_molalities)

        # ? compute osmotic coefficient
        phi = 1 + (
            float(np.dot(ion_molalities, derivatives)) -
            gibbs
        ) / sum(ion_molalities)

        # ? compute the natural logarithm of the mean ionic activity coefficient
        ln_gamma_mean = float(
            np.dot(stoichiometry, derivatives) / sum(stoichiometry))

    # ? compute the mean ionic activity coefficient
    gamma_mean = float(np.exp(ln_gamma_mean))

    # ? compute the water activity
    water_activity = calc_water_activity(
        salt_molality=salt_molality,
        osmotic_coefficient=phi,
        nu_cation=int(stoichiometry[0]),
        nu_anion=int(stoichiometry[1]),
        water_molar_mass=float(model_input.get(
            "water_molar_mass", 0.01801528)),
    )

    # ! gamma_mean is not an individual single-ion activity coefficient.
    res = {
        "property_name": "mean ionic activity coefficient",
        "model": "PITZER",
        "formulation": formulation,
        "components": components,
        "value": gamma_mean,
        "unit": 1,
        "symbol": "AcCo_IONIC_MEAN",
    }

    # ? collect other relevant values for output
    other_values = {
        "salt_molality": salt_molality,
        "molality_unit": "mol/kg",
        "ion_molalities": ion_molalities.tolist(),
        "charges": charges.tolist(),
        "stoichiometry": stoichiometry.tolist(),
        "ionic_strength": ionic_strength,
        "ionic_strength_unit": "mol/kg",
        "net_charge": calc_net_charge(ion_molalities, charges),
        "ln_gamma_mean": ln_gamma_mean,
        "gamma_mean": gamma_mean,
        "gibbs_excess_per_kg_rt": gibbs,
        "osmotic_coefficient": phi,
        "water_activity": water_activity,
        "water_molar_mass": float(model_input.get("water_molar_mass", 0.01801528)),
        "parameter_temperature": model_input.get("temperature"),
        "parameters": {
            "beta0": params.beta0,
            "beta1": params.beta1,
            "c_phi": params.c_phi,
            "beta2": params.beta2,
            "alpha1": params.alpha1,
            "alpha2": params.alpha2,
            "alpha": params.alpha1,  # Legacy output alias.
            "A_phi": params.A_phi,
            "b": params.b,
        },
    }
    return res, other_values
