"""Molality-based binary and multicomponent Pitzer activity models."""
# import libs
from typing import Any, Dict, List, Optional, Tuple, cast

import numpy as np
import pycuc
from pythermodb_settings.models import Component, Temperature
# locals
from ...plugin import ACTIVITY_MODELS
from ...utils import add_attributes
from .binarycomponent import _is_finite_integer, calculate_binary
from .components import normalize_molalities, normalize_pitzer_components
from .gibbs import evaluate_gibbs
from .multicomponent import (
    calc_Z,
    calc_multicomponent_ionic_strength,
    calc_multicomponent_net_charge,
    validate_multicomponent_electroneutrality,
)
from .parameters import PitzerParameterSet


# SECTION: Public Pitzer model
class Pitzer:
    """Pitzer activity model with binary and multicomponent formulations.

    Set ``formulation`` to one of:

    * ``binary_pitzer`` (default): a fully dissociated binary electrolyte
    supporting single- and double-alpha parameterization. It calculates
    the mean ionic activity coefficient.
    * ``multicomponent_pitzer_v2``: an aqueous mixture described by
    ``Component`` objects and a caller-supplied ``PitzerParameterSet``. It
    calculates conventional species activity coefficients and can also
    calculate a mean ionic coefficient when stoichiometry is supplied.

    All formulations calculate osmotic coefficient and water activity on a
    molality basis. None performs speciation; the ionic state and resolved
    parameters must be supplied by the caller.
    """

    formulation = "binary_pitzer"

    def __init__(
        self,
        components: List[Any],
        datasource: Optional[Dict[str, Any]] = None,
        equationsource: Optional[Dict[str, Any]] = None,
        formulation: str = "binary_pitzer",
        **kwargs: Any,
    ) -> None:
        # ? Select the component representation for the requested formulation.
        binary_formulations = ("binary_pitzer",)
        if formulation not in (*binary_formulations, "multicomponent_pitzer_v2"):
            raise ValueError(f"Unsupported Pitzer formulation '{formulation}'")
        self._species_components: list[Component] = []
        self.components: list[str] | list[Component]
        if formulation in binary_formulations:
            if not isinstance(components, list) or len(components) != 2:
                raise ValueError(
                    "Binary Pitzer requires exactly [cation, anion] components")
            self.components = [
                self._component_key(component) for component in components
            ]
        else:
            normalize_pitzer_components(components)
            self._species_components = cast(list[Component], components)
            self.components = self._species_components
        self.formulation = formulation
        self.datasource = {} if datasource is None else datasource
        self.equationsource = {} if equationsource is None else equationsource

    # SECTION: Formulation dispatch
    @add_attributes(metadata=ACTIVITY_MODELS["PITZER"])
    def cal(
        self,
        model_input: Dict[str, Any]
    ) -> Tuple[Dict[str, Any], Dict[str, Any]]:
        """
        Calculate activity coefficients and solvent properties for the selected formulation.

        Parameters
        ----------
        model_input : dict
            Dictionary containing the input data for the calculation, including component molalities, temperature, and other relevant parameters.

        Returns
        -------
        Tuple[Dict[str, Any], Dict[str, Any]]
            A tuple containing the calculated activity coefficients and solvent properties, along with any additional calculation details.
        """
        if not isinstance(model_input, dict):
            raise TypeError("model_input must be a dictionary")

        if self.formulation == "multicomponent_pitzer_v2":
            return self._cal_multicomponent_v2(model_input)

        return calculate_binary(
            model_input, cast(list[str], self.components), self.formulation
        )

    # SECTION: Multicomponent property calculation
    def _cal_multicomponent_v2(
        self, model_input: Dict[str, Any]
    ) -> Tuple[Dict[str, Any], Dict[str, Any]]:
        """Calculate ionic multicomponent Pitzer properties from true species."""
        components = self._species_components
        (
            temperature,
            temperature_K,
            molalities,
            parameters,
            strict_parameters,
            water_molar_mass,
        ) = self._validate_multicomponent_input(model_input)

        # ! The supplied ionic state must be electrically neutral.
        normalized = normalize_molalities(components, molalities)
        validate_multicomponent_electroneutrality(components, normalized)
        ionic_strength = calc_multicomponent_ionic_strength(
            components, normalized)
        charge_molality = calc_Z(components, normalized)
        # NOTE: The Gibbs derivatives give the species log activity coefficients.
        gibbs, derivatives, phi, ln_aw = evaluate_gibbs(
            components, normalized, parameters, strict_parameters, water_molar_mass
        )
        ln_gamma = {
            component.get_key("Formula-State"): float(value)
            for component, value in zip(components, derivatives)
        }
        gamma = {key: float(np.exp(value)) for key, value in ln_gamma.items()}
        water_activity = float(np.exp(ln_aw))
        component_ids = [
            component.get_key("Formula-State") for component in components
        ]

        # Assemble the primary result and its calculation details.
        res = {
            "property_name": "activity coefficients",
            "model": "PITZER",
            "formulation": self.formulation,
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
            ln_mean = self._mean_ionic_log_activity(
                model_input["stoichiometry"], components, ln_gamma
            )
            other_values["ln_gamma_mean"] = ln_mean
            other_values["gamma_mean"] = float(np.exp(ln_mean))

        return res, other_values

    # SECTION: Multicomponent input validation
    @staticmethod
    def _validate_multicomponent_input(
        model_input: Dict[str, Any],
    ) -> tuple[Temperature, float, Any, PitzerParameterSet, bool, float]:
        """Validate calculation inputs and convert temperature to kelvin."""
        temperature = model_input.get("temperature")
        if not isinstance(temperature, Temperature):
            raise TypeError(
                "Pitzer v2 temperature must be a pythermodb_settings Temperature"
            )
        molalities = model_input.get("molalities")
        if molalities is None:
            raise ValueError("Pitzer v2 requires molalities in model_input")
        parameters = model_input.get("parameters")
        # NOTE: Parameters must already be resolved for the supplied state.
        if model_input.get("model_source") is not None:
            raise NotImplementedError(
                "Pitzer ModelSource parameter resolution is not implemented; "
                "supply a resolved PitzerParameterSet"
            )
        if model_input.get("pressure") is not None:
            raise NotImplementedError(
                "Pitzer pressure-dependent parameter resolution is not implemented"
            )
        if not isinstance(parameters, PitzerParameterSet):
            raise TypeError(
                "Pitzer v2 parameters must be a PitzerParameterSet")
        strict_parameters = model_input.get("strict_parameters", True)
        if not isinstance(strict_parameters, bool):
            raise TypeError("strict_parameters must be a boolean")
        water_molar_mass = float(model_input.get(
            "water_molar_mass", 0.01801528))
        if not np.isfinite(water_molar_mass) or water_molar_mass <= 0.0:
            raise ValueError("water_molar_mass must be finite and positive")

        # Keep the original temperature as metadata and validate its kelvin value.
        temperature_K = pycuc.convert_from_to(
            temperature.value, temperature.unit, "K"
        )
        if not np.isfinite(temperature_K) or temperature_K <= 0:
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
    @staticmethod
    def _mean_ionic_log_activity(
        stoichiometry: Any,
        components: list[Component],
        ln_gamma: dict[str, float],
    ) -> float:
        """Validate ionic stoichiometry and calculate its mean log activity."""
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

        # ! A mean ionic coefficient requires electroneutral stoichiometry.
        net_charge = sum(
            component_by_id[key].get_net_charge() * nu
            for key, nu in stoichiometry.items()
        )
        if net_charge != 0:
            raise ValueError("stoichiometry must be electroneutral")

        weighted_sum = sum(
            ln_gamma[key] * nu for key, nu in stoichiometry.items()
        )
        return weighted_sum / sum(stoichiometry.values())

    # SECTION: Binary component identifiers
    @staticmethod
    def _component_key(component: Any) -> str:
        if hasattr(component, "get_formula_state"):
            key = str(component.get_formula_state())
        else:
            key = str(component).strip()
        if not key:
            raise ValueError("Pitzer component keys cannot be empty")
        return key
