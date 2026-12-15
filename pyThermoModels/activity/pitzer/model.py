"""Molality-based binary and multicomponent Pitzer activity models."""
# import libs
from typing import Any, Dict, List, Optional, Tuple, cast

from pythermodb_settings.models import Component
# locals
from ...plugin import ACTIVITY_MODELS
from ...utils import add_attributes
from .binarycomponent import calculate_binary
from .components import normalize_pitzer_components
from .multicomponent_calculation import calculate_multicomponent


# SECTION: Public Pitzer model
class Pitzer:
    """Pitzer activity model with binary and multicomponent formulations.

    Set ``formulation`` to one of:

    * ``binary_pitzer`` (default): a fully dissociated binary electrolyte
    supporting single- and double-alpha parameterization. It calculates
    the mean ionic activity coefficient.
    * ``multicomponent_pitzer``: an aqueous mixture described by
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
        # NOTE: Select the component representation for the requested formulation.
        binary_formulations = ("binary_pitzer",)

        # check if the requested formulation is supported
        if formulation not in (*binary_formulations, "multicomponent_pitzer"):
            raise ValueError(f"Unsupported Pitzer formulation '{formulation}'")

        # NOTE: Store the species components separately for multicomponent calculations.
        self._species_components: list[Component] = []
        self.components: list[str] | list[Component]

        # check the component list based on the formulation
        if formulation in binary_formulations:
            if not isinstance(components, list) or len(components) != 2:
                raise ValueError(
                    "Binary Pitzer requires exactly [cation, anion] components"
                )

            # set component keys for binary formulation (formula)
            self.components = [
                self._component_key(component) for component in components
            ]
        else:
            # normalize and store components for multicomponent formulation
            normalize_pitzer_components(components)
            self._species_components = cast(list[Component], components)
            self.components = self._species_components

        # NOTE: Store the formulation and data sources for later use.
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

        if self.formulation == "multicomponent_pitzer":
            return calculate_multicomponent(
                model_input,
                self._species_components,
                self.formulation
            )

        return calculate_binary(
            model_input,
            cast(list[str], self.components),
            self.formulation
        )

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
