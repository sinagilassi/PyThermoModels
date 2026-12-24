# import libs
import logging
from typing import Any, Dict, List, Tuple
from pyreactlab_core.models.reaction import Reaction
from pythermodb_settings.models import Component

# NOTE: set up logger
logger = logging.getLogger(__name__)

# ! ::: species classification


def classify_species(
    species: dict[str, int] | List[str] | List[Component] | List[Reaction],
    solvent: str = "H2O",
) -> dict[str, list[str]]:
    """
    Split unique aqueous species IDs by charge, excluding water.

    Parameters
    ----------
    species : dict[str, int] | List[str] | List[Component] | List[reaction]
        Dictionary mapping species IDs to their charges, list of species in string form, list of Component instances, or list of Reaction instances.
    solvent : str, optional
        The solvent species ID, by default "H2O".

    Returns
    -------
    dict[str, list[str]]
        Dictionary with keys "cations", "anions", "neutrals", and "solvent",
        each containing a list of species IDs belonging to that category.

    Notes
    -----
    1. Species are classified into cations, anions, neutrals, and solvent based on their charges.
    2. List of species in string form is defined as the following format: ["species_id{charge}, "species_id"], the species without charge is considered as neutral.
    3. List of species in the form of Component instances should have their charges determined from the Component attributes.

    """

    try:
        if isinstance(species, dict):
            # ! dict
            res = classify_species_dict_(species)
        elif (
            isinstance(species, list) and
            all(isinstance(i, str) for i in species)
        ):
            # ! strings
            res = {}
        elif (
            isinstance(species, list) and
            all(isinstance(i, Component) for i in species)
        ):
            # ! components
            res = {}
        elif (
            isinstance(species, list) and
            all(isinstance(i, Reaction) for i in species)
        ):
            # ! reactions
            res = {}
        else:
            raise NotImplementedError(
                "Classification for this type of species is not implemented."
            )

        # NOTE: add solvent to the result
        if solvent not in res:
            res["solvent"] = [solvent]

        # res
        return res
    except Exception as e:
        logger.error(f"Error classifying species: {e}")
        return {"cations": [], "anions": [], "neutrals": [], "solvent": []}

# ! dictionary based species classification


def classify_species_dict_(
    species: dict[str, int],

) -> dict[str, list[str]]:
    """
    Split unique aqueous species IDs by charge, excluding water.

    Parameters
    ----------
    species : dict[str, int]
        Dictionary mapping species IDs to their charges.

    Returns
    -------
    dict[str, list[str]]
        Dictionary with keys "cations", "anions", "neutrals", and "solvent",
        each containing a list of species IDs belonging to that category.
    """

    solutes = sorted(
        item for item in species
    )

    return {
        "cations": [
            i for i in solutes if species[i] > 0
        ],
        "anions": [
            i for i in solutes if species[i] < 0
        ],
        "neutrals": [
            i for i in solutes if species[i] == 0
        ],
    }
