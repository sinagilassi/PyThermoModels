"""Multicomponent Pitzer calculation and input validation."""
# import libs
from typing import Any, Dict, Tuple

import numpy as np
import pycuc
from pythermodb_settings.models import Component, Temperature
# locals
from .binarycomponent import _is_finite_integer
from .components import normalize_molalities
from .gibbs import evaluate_gibbs
from .multicomponent import (
    calc_Z,
    calc_multicomponent_ionic_strength,
    calc_multicomponent_net_charge,
    validate_multicomponent_electroneutrality,
)
from .parameters import PitzerParameterSet


# SECTION: Multicomponent property calculation
def calculate_multicomponent(
    model_input: Dict[str, Any],
    components: list[Component],
    formulation: str
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """
    Calculate ionic multicomponent Pitzer properties from true species.

    Parameters
    ----------
    model_input : dict
        Dictionary containing the model input parameters.
    components : list[Component]
        List of chemical components involved in the calculation.
    formulation : str
        The formulation used for the Pitzer model.

    Returns
    -------
    Tuple[Dict[str, Any], Dict[str, Any]]
        A tuple containing the primary result dictionary and the additional details dictionary.

    """
    # NOTE: Validate and extract the necessary input parameters from the model input.
    (
        temperature,
        temperature_K,
        molalities,
        parameters,
        strict_parameters,
        water_molar_mass,
    ) = _validate_multicomponent_input(model_input)

    # ! The supplied ionic state must be electrically neutral.
    # NOTE: Normalize the molalities to ensure consistency.
    normalized = normalize_molalities(components, molalities)

    # NOTE: Ensure the normalized molalities are used for subsequent calculations.
    validate_multicomponent_electroneutrality(components, normalized)

    # NOTE: Calculate the ionic strength and charge molality based on the normalized molalities.
    ionic_strength = calc_multicomponent_ionic_strength(
        components,
        normalized
    )

    charge_molality = calc_Z(components, normalized)

    # NOTE: The Gibbs derivatives give the species log activity coefficients.
    gibbs, derivatives, phi, ln_aw = evaluate_gibbs(
        components, normalized, parameters, strict_parameters, water_molar_mass
    )

    # NOTE: Convert the Gibbs derivatives into log activity coefficients and activity coefficients.
    ln_gamma = {
        component.get_key("Formula-State"): float(value)
        for component, value in zip(components, derivatives)
    }
    gamma = {key: float(np.exp(value)) for key, value in ln_gamma.items()}

    # NOTE: Calculate the water activity from its logarithm.
    water_activity = float(np.exp(ln_aw))

    # NOTE: Extract the component identifiers for the result assembly.
    component_ids = [
        component.get_key("Formula-State") for component in components
    ]

    # Assemble the primary result and its calculation details.
    res = {
        "property_name": "activity coefficients",
        "model": "PITZER",
        "formulation": formulation,
        "components": component_ids,
        "value": gamma,
        "unit": 1,
        "symbol": "gamma_i",
    }
    other_values = {
        "temperature": temperature.model_dump(),
        "temperature_K": temperature_K,
        "molalities": normalized,
        "ionic_strength": ionic_strength,
        "ionic_strength_unit": "mol/kg",
        "Z": charge_molality,
        "net_charge": calc_multicomponent_net_charge(components, normalized),
        "ln_activity_coefficients": ln_gamma,
        "activity_coefficients": gamma,
        "osmotic_coefficient": phi,
        "water_activity": water_activity,
        "ln_water_activity": ln_aw,
        "gibbs_excess_per_kg_rt": gibbs,
        "parameter_provenance": parameters.provenance,
        "warnings": (
            [
                "Missing interactions may have been treated as zero "
                "because strict_parameters=False"
            ]
            if not strict_parameters
            else []
        ),
        "water_molar_mass": water_molar_mass,
        "strict_parameters": strict_parameters,
        "parameters": parameters,
        "component_metadata": {
            component.get_key("Formula-State"): {
                "formula": component.formula,
                "name": component.name,
                "state": component.state,
                "charge": component.get_net_charge(),
                "species_type": component.species_type,
            }
            for component in components
        },
    }
    # ? Calculate a mean ionic coefficient when stoichiometry is supplied.
    if "stoichiometry" in model_input:
        ln_mean = _mean_ionic_log_activity(
            model_input["stoichiometry"], components, ln_gamma
        )
        other_values["ln_gamma_mean"] = ln_mean
        other_values["gamma_mean"] = float(np.exp(ln_mean))

    return res, other_values

# SECTION: Multicomponent input validation


def _validate_multicomponent_input(
    model_input: Dict[str, Any],
) -> tuple[Temperature, float, Any, PitzerParameterSet, bool, float]:
    """
    Validate calculation inputs and extract necessary parameters.

    Parameters
    ----------
    model_input : Dict[str, Any]
        Dictionary containing the model input parameters.

    Returns
    -------
    tuple[Temperature, float, Any, PitzerParameterSet, bool, float]
        A tuple containing the validated temperature, temperature in kelvin,
        molalities, Pitzer parameter set, strict parameter flag, and water molar mass.
    """
    # ! Extract and validate the temperature from the model input.
    temperature = model_input.get("temperature")
    if not isinstance(temperature, Temperature):
        raise TypeError(
            "Pitzer v2 temperature must be a pythermodb_settings Temperature"
        )

    # ! Extract and validate the molalities from the model input.
    molalities = model_input.get("molalities")
    if molalities is None:
        raise ValueError("Pitzer v2 requires molalities in model_input")

    # ! Extract and validate the Pitzer parameters from the model input.
    parameters = model_input.get("parameters")

    # ! Parameters must already be resolved for the supplied state.
    if model_input.get("model_source") is not None:
        raise NotImplementedError(
            "Pitzer ModelSource parameter resolution is not implemented; "
            "supply a resolved PitzerParameterSet"
        )

    # ! Check for unsupported model source resolution.
    if model_input.get("pressure") is not None:
        raise NotImplementedError(
            "Pitzer pressure-dependent parameter resolution is not implemented"
        )

    # ! Validate that the parameters are of the correct type.
    if not isinstance(parameters, PitzerParameterSet):
        raise TypeError(
            "Pitzer v2 parameters must be a PitzerParameterSet")

    # ! Extract and validate the strict parameters flag and water molar mass.
    strict_parameters = model_input.get("strict_parameters", True)
    if not isinstance(strict_parameters, bool):
        raise TypeError("strict_parameters must be a boolean")

    # ! Extract and validate the water molar mass.
    water_molar_mass = float(model_input.get(
        "water_molar_mass", 0.01801528)
    )
    if (
        not np.isfinite(water_molar_mass) or
        water_molar_mass <= 0.0
    ):
        raise ValueError("water_molar_mass must be finite and positive")

    # Keep the original temperature as metadata and validate its kelvin value.
    temperature_K = pycuc.convert_from_to(
        temperature.value, temperature.unit, "K"
    )
    if (
        not np.isfinite(temperature_K) or
        temperature_K <= 0
    ):
        raise ValueError("temperature must be finite and positive")
    return (
        temperature,
        temperature_K,
        molalities,
        parameters,
        strict_parameters,
        water_molar_mass,
    )

# SECTION: Mean ionic activity


def _mean_ionic_log_activity(
    stoichiometry: Any,
    components: list[Component],
    ln_gamma: dict[str, float],
) -> float:
    """
    Validate ionic stoichiometry and calculate its mean log activity.

    Parameters
    ----------
    stoichiometry : Any
        Mapping of component identifiers to their stoichiometric coefficients.
    components : list[Component]
        List of supported Component instances.
    ln_gamma : dict[str, float]
        Logarithmic activity coefficients keyed by component identifiers.

    Returns
    -------
    float
        Mean ionic logarithmic activity.
    """
    if not isinstance(stoichiometry, dict) or not stoichiometry:
        raise ValueError(
            "stoichiometry must be a nonempty component-to-integer mapping"
        )

    component_by_id = {
        component.get_key("Formula-State"): component
        for component in components
    }
    if any(
        key not in component_by_id or not _is_finite_integer(nu) or nu <= 0
        for key, nu in stoichiometry.items()
    ):
        raise ValueError(
            "stoichiometry must contain known components and positive integers"
        )
    if any(component_by_id[key].get_net_charge() == 0 for key in stoichiometry):
        raise ValueError("mean ionic stoichiometry must contain ions only")

    # ! A mean ionic coefficient requires electro-neutral stoichiometry.
    net_charge = sum(
        component_by_id[key].get_net_charge() * nu
        for key, nu in stoichiometry.items()
    )
    if net_charge != 0:
        raise ValueError("stoichiometry must be electro-neutral")

    weighted_sum = sum(
        ln_gamma[key] * nu for key, nu in stoichiometry.items()
    )
    return weighted_sum / sum(stoichiometry.values())
