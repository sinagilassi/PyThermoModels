# import libs
import logging
import re
from collections.abc import Mapping, Sequence
from typing import List, cast
from pyreactlab_core.models.reaction import Reaction
from pythermodb_settings.models import Component

# NOTE: set up logger
logger = logging.getLogger(__name__)

# SECTION: Utilities

# ! charge extraction from species ID
# NOTE : Define species ID pattern for parsing charges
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

# ! ::: species classification


def classify_species(
    species: Mapping[str, int] | Sequence[str] | Sequence[Component] | Sequence[Reaction],
    solvent: str | Component = "H2O",
) -> dict[str, list[str]]:
    """
    Split unique aqueous species IDs by charge, excluding water.

    Parameters
    ----------
    species : Mapping[str, int] | Sequence[str] | Sequence[Component] | Sequence[Reaction]
        Mapping of species IDs to their charges, or a sequence of species ID strings, Component instances, or Reaction instances.
        A single string is not accepted.
    solvent : str | Component, optional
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
        if isinstance(species, Mapping):
            # ! mapping
            res = classify_species_dict_(dict(species))
        else:
            # a str is itself a Sequence[str], so it would be split into characters
            if isinstance(species, str):
                raise TypeError(
                    "Species must be a collection, not a single string."
                )
            items = list(species)

            if all(isinstance(i, str) for i in items):
                # ! str
                res = classify_species_str_(cast(list[str], items))
            elif all(isinstance(i, Component) for i in items):
                # ! components
                res = classify_species_component_(
                    cast(list[Component], items)
                )
            elif all(isinstance(i, Reaction) for i in items):
                # ! reactions
                res = classify_species_reaction_(cast(list[Reaction], items))
            else:
                raise NotImplementedError(
                    "Classification for this type of species is not implemented."
                )

        # NOTE: add solvent to the result
        if solvent not in res:
            # check
            if isinstance(solvent, str):
                res["solvent"] = [solvent]
            elif isinstance(solvent, Component):
                res["solvent"] = [solvent.get_formula_state()]
            else:
                raise ValueError(
                    "Solvent must be either a string or a Component instance."
                )

        # res
        return res
    except Exception as e:
        logger.error(f"Error classifying species: {e}")
        return {"cations": [], "anions": [], "neutrals": [], "solvent": []}

# ! dictionary-based species classification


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


# ! string-based species classification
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
    # init vars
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

# ! Component-based species classification


def classify_species_component_(
        species: List[Component]
) -> dict[str, list[str]]:
    """
    Classify species based on their component objects, excluding water.

    Parameters
    ----------
    species : List[Component]
        List of species represented as Component objects.

    Returns
    -------
    dict[str, list[str]]
        Dictionary with keys "cations", "anions", "neutrals", and "solvent",
        each containing a list of species IDs belonging to that category.
    """
    # init vars
    cations = []
    anions = []
    neutrals = []

    # looping through species
    for comp in species:
        # check types
        if comp.is_cation():
            cations.append(comp.get_formula_state())
        elif comp.is_anion():
            anions.append(comp.get_formula_state())
        else:
            neutrals.append(comp.get_formula_state())

    return {
        "cations": cations,
        "anions": anions,
        "neutrals": neutrals,
    }

# ! Reaction-based species classification


def classify_species_reaction_(
        species: List[Reaction]
) -> dict[str, list[str]]:
    """
    Classify species based on their reaction objects, excluding water.

    Parameters
    ----------
    species : List[Reaction]
        List of species represented as Reaction objects.

    Returns
    -------
    dict[str, list[str]]
        Dictionary with keys "cations", "anions", "neutrals", and "solvent",
        each containing a list of species IDs belonging to that category.
    """
    # init vars
    cations = []
    anions = []
    neutrals = []

    # looping through species
    for rxn in species:

        # NOTE: get components
        comps_ = rxn.available_components

        # check
        if len(comps_) != 0:

            # looping through components obtained from species ids
            for comp in rxn.available_components:
                if comp.is_cation():
                    cations.append(comp.get_formula_state())
                elif comp.is_anion():
                    anions.append(comp.get_formula_state())
                else:
                    neutrals.append(comp.get_formula_state())
        else:
            # get components from species ids
            comps_ = rxn.all_components

            # looping through components obtained from species ids
            for comp in comps_:
                # classify component from species id
                _, charge, _ = parse_species_id_(comp)

                # check
                if charge > 0:
                    cations.append(comp)
                elif charge < 0:
                    anions.append(comp)
                else:
                    neutrals.append(comp)

    return {
        "cations": cations,
        "anions": anions,
        "neutrals": neutrals,
    }
