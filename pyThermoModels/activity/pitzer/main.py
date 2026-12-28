# import libs
import logging
from collections.abc import Sequence, Mapping
from typing import List, Dict
from itertools import product, combinations, combinations_with_replacement
from pythermodb_settings.models import Component
from pyreactlab_core.models import Reaction
# ! locals
from .utils import classify_species

# NOTE: setup logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

# ! :::
Key = tuple[str, ...]


def get_parameter_combinations(
    species: Mapping[str, int] | Sequence[str] | Sequence[Component] | Sequence[Reaction],
    solvent: str | Component = "H2O",
    *,
    include_extended: bool = False,
) -> dict[str, list[Key]]:
    """Generate canonical candidate keys, sorted within symmetric slots.

    beta2/alpha2 keys are candidates only; activation is library-dependent.
    Eta uses distinct same-sign ion pairs (transformed convention).
    Mu keys use the internal unordered neutral-only monomial convention.
    The extended subset does not include two-neutral/one-ion mu terms.
    """
    try:
        # SECTION: Classify species into cations, anions, and neutrals
        groups = classify_species(
            species=species,
            solvent=solvent
        )

        # extract classified groups
        c, a, n, s = (
            groups[k]
            for k in ("cations", "anions", "neutrals", "solvent")
        )

        # SECTION: Generate parameter combinations for different interaction types
        # ! cation-anion interactions (for beta0, beta1, beta2, alpha1, alpha2, C_phi)
        ca = list(product(c, a))

        # ! same-sign interactions (theta)
        theta = list(combinations(c, 2)) + list(combinations(a, 2))

        # ! three-ion interactions (psi)
        # ? cca (cation-cation-anion)
        psi = [(i, j, k) for i, j in combinations(c, 2) for k in a]
        # ? aac (anion-anion-cation)
        psi += [(i, j, k) for i, j in combinations(a, 2) for k in c]

        # ! ion-neutral interactions (lambda)
        # ? n-c (neutral-cation) & n-a (neutral-anion)
        lam = list(product(n, c)) + list(product(n, a))
        # ? n-n (neutral-neutral)
        lam += list(combinations_with_replacement(n, 2))

        # ! three-body ion-neutral interactions (zeta)
        # ? n-c-a (neutral-cation-anion)
        zeta = list(product(n, c, a))

        # ! initialize keys dictionary with cation-anion interactions for beta and alpha parameters
        keys = {
            name: ca.copy() for name in
            ("beta0", "beta1", "beta2", "alpha1", "alpha2", "C_phi")
        }

        # ! update keys dictionary with other interaction types
        keys.update(theta=theta, psi=psi, lambda_=lam, zeta_G=zeta)

        # SECTION: Include extended interaction types if requested
        if include_extended:
            same_sign = list(combinations(c, 2)) + list(combinations(a, 2))
            keys["eta_G"] = [(k, i, j) for k in n for i, j in same_sign]
            keys["mu_G"] = list(combinations_with_replacement(n, 3))

        # res
        return keys
    except Exception as e:
        logger.error(f"Error generating parameter combinations: {e}")
        return {}
