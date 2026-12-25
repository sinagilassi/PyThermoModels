# import libs
import logging
import re
from typing import Any, Dict, List, Tuple, cast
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
            # ! str
            res = classify_species_str_(cast(list[str], species))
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


# ! charge extraction from species ID
# SECTION: Define species ID pattern for parsing charges
_SPECIES_PATTERN = re.compile(
    r"(?P<species>[^{}\s]+?)"
    r"(?:\{(?P<charge>[+-]\d*|\d+[+-]|0)?\})?"
    r"(?:-(?P<phase>[A-Za-z]+))?"
)


def parse_species_id_(
        species_id: str
) -> tuple[str, int, str]:
    """
    Extract species name and charge from a species identifier.

    Parameters
    ----------
    species_id : str
        Species identifier string, potentially including charge and phase.

    Returns
    -------
    tuple[str, int, str]
        A tuple containing the species name, charge as an integer, and phase as a string.
    """
    match = _SPECIES_PATTERN.fullmatch(species_id)

    if match is None:
        raise ValueError(f"Invalid species identifier: {species_id!r}")

    species = match.group("species")
    charge = match.group("charge")
    phase = match.group("phase")

    # Neutral species
    if charge is None:
        if phase is None:
            return species, 0, "None"
        else:
            return species, 0, phase

    # Implicit unit charge
    if charge in ("+", "-"):
        charge += "1"

    # Normalize sign-last format
    elif charge[-1] in ("+", "-"):
        charge = charge[-1] + charge[:-1]

    return species, int(charge), phase


# ! string based species classification
def classify_species_str_(
    species: list[str],
) -> dict[str, list[str]]:
    """
    Split unique aqueous species IDs by charge, excluding water.

    Parameters
    ----------
    species : list[str]
        List of species IDs in string form, with optional charges.

    Returns
    -------
    dict[str, list[str]]
        Dictionary with keys "cations", "anions", "neutrals", and "solvent",
        each containing a list of species IDs belonging to that category.
    """

    cations = []
    anions = []
    neutrals = []

    for s in species:
        _, charge, _ = parse_species_id_(s)

        # check species
        if charge > 0:
            cations.append(s)
        elif charge < 0:
            anions.append(s)
        else:
            neutrals.append(s)

    return {
        "cations": cations,
        "anions": anions,
        "neutrals": neutrals,
    }
