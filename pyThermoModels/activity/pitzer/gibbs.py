"""
Canonical molality-basis Pitzer excess Gibbs energy and derivatives.
Its inputs are resolved before differentiation; ionic strength remains variable.
"""
# import libs
from itertools import combinations
from math import isfinite, sqrt
from collections.abc import Mapping
from typing import Any, Callable, cast

import autograd.numpy as _autograd_numpy
from pythermodb_settings.models import Component
# from autograd import grad
from autograd import grad as _autograd_grad
import numpy as np
# locals
from .components import normalize_molalities, normalize_pitzer_components
from .interactions import (
    make_binary_interaction_key,
    make_theta_key,
    make_psi_cc_a_key,
    make_psi_c_aa_key,
    require_parameter
)
from .parameters import (
    PitzerMultiComponentBinaryParameters,
    PitzerParameterSet,
    PitzerThetaParameter,
    PitzerPsiParameter
)


# Autograd populates its NumPy functions dynamically, which static analyzers
# cannot reliably discover. Keep the Autograd functions for differentiation.
# Autograd NumPy
anp = cast(Any, _autograd_numpy)

# Autograd gradient
grad = cast(
    Callable[[Callable[[Any], Any]], Callable[[Any], Any]],
    _autograd_grad
)

# ! ::: Gibbs gradient


def gibbs_gradient(
        kernel: Callable[[Any], Any],
        molalities: np.ndarray
) -> np.ndarray:
    """
    Differentiate a scalar kernel using autograd's curried public API.

    Parameters
    ----------
    kernel : Callable[[Any], Any]
        Scalar function of molalities to differentiate.
    molalities : np.ndarray
        Array of molalities at which to evaluate the gradient.

    Returns
    -------
    np.ndarray
        Gradient of the kernel with respect to molalities at the given point.
    """
    gradient_function = grad(kernel)

    derivatives = gradient_function(molalities)

    return np.asarray(derivatives, dtype=float)

# SECTION: Auxiliary functions for Pitzer model

# ! ::: g(x) function


def _g(x):
    # Branching on a scalar is supported by autograd. The series avoids the
    # subtraction of nearly equal numbers in the closed expression.
    if abs(x) < 1e-3:
        return 1 - 2*x/3 + x*x/4 - x**3/15 + x**4/72 - x**5/420
    return 2 * (-anp.expm1(-x) - x*anp.exp(-x)) / x**2


# ! ::: j(x) function
def _j(x):
    # Pitzer (1975), eq. 47; see Wolery et al. (2010), Appendix A.
    return x / (4 + 4.581*x**(-0.7237)*anp.exp(-0.012*x**0.528))


# ! ::: Lookup function for Pitzer parameters
def _lookup(
        mapping,
        key,
        family,
        strict,
        typ=None
):
    """
    Lookup a Pitzer parameter from the mapping using the specified key and family.

    Parameters
    ----------
    mapping : dict
        Dictionary containing Pitzer parameters.
    key : tuple
        Key identifying the interaction.
    family : str
        Family of the parameter (e.g., "binary", "theta", "psi").
    strict : bool
        Whether to enforce strict parameter checking.
    typ : type, optional
        Expected type of the parameter value.

    Returns
    -------
    value : object or None
        The parameter value if found and valid, otherwise None.
    """
    value = require_parameter(mapping, key, family, strict)
    if value is not None and typ is not None and not isinstance(value, typ):
        raise TypeError(
            f"{family} parameter for {key!r} must be {typ.__name__}")
    return value

# ! ::: Prepare terms for Pitzer model


def prepare_terms(
        components,
        values,
        params,
        strict=True
):
    """
    Resolve and validate interaction keys without discarding zero species.

    This function identifies cations, anions, and neutral species,
    and prepares the necessary interaction terms for the Pitzer model,
    including binary, theta, psi, and lambda interactions.

    Parameters
    ----------
    components : list
        List of chemical components.
    values : dict
        Dictionary of component values keyed by "Formula-State".
    params : object
        Object containing Pitzer model parameters.
    strict : bool, optional
        Whether to enforce strict parameter checking (default is True).

    Returns
    -------
    binary : list
        List of binary interaction terms.
    pairs : list
        List of theta interaction pairs.
    triples : list
        List of psi interaction triples.
    neutral_pairs : list
        List of lambda interaction pairs.
    zetas : list
        List of zeta interaction terms.
    """
    # NOTE: cation identification and categorization
    cations = [i for i, c in enumerate(components) if c.is_cation()]

    # NOTE: anion identification and categorization
    anions = [i for i, c in enumerate(components) if c.is_anion()]

    # NOTE: neutral species identification and categorization
    neutrals = [i for i, c in enumerate(components) if c.is_neutral()]

    # NOTE: initialize interaction term lists
    binary, pairs, triples, neutral_pairs, zetas = [], [], [], [], []

    # NOTE: resolve binary interactions between cations and anions
    for i in cations:
        for j in anions:
            p = _lookup(params.binary, make_binary_interaction_key(
                components[i], components[j]), "binary", strict, PitzerMultiComponentBinaryParameters)
            if p is not None:
                binary.append((i, j, p))

    # NOTE: resolve theta and psi interactions for cation-cation and anion-anion pairs
    for group, opposite, cation_pair in ((cations, anions, True), (anions, cations, False)):
        for i, j in combinations(group, 2):
            p = _lookup(params.theta, make_theta_key(
                components[i], components[j]), "theta", strict, PitzerThetaParameter)
            if isinstance(p, PitzerThetaParameter):
                zi, zj = components[i].get_net_charge(
                ), components[j].get_net_charge()
                if zi != zj and params.j_strategy is None:
                    raise ValueError(
                        "Unequal-charge mixing requires an explicit source-matched j_strategy")
                pairs.append((i, j, p.theta))
            for k in opposite:
                key = make_psi_cc_a_key(components[i], components[j], components[k]) if cation_pair else make_psi_c_aa_key(
                    components[k], components[i], components[j])
                p = _lookup(params.psi_cc_a if cation_pair else params.psi_c_aa, key,
                            "psi_cc_a" if cation_pair else "psi_c_aa", strict, PitzerPsiParameter)
                if isinstance(p, PitzerPsiParameter):
                    triples.append((i, j, k, p.psi))

    # NOTE: resolve neutral interactions and zeta terms
    formulas = [c.get_key("Formula") for c in components]

    # NOTE: Loop over neutral species to resolve lambda and zeta interactions
    for i in neutrals:
        for j in cations + anions:
            p = _lookup(params.lambda_ni,
                        (formulas[i], formulas[j]), "lambda_ni", strict)
            if p is not None:
                neutral_pairs.append((i, j, float(cast(Any, p)), 2))
        for j in neutrals:
            if j < i:
                continue
            key = tuple(sorted((formulas[i], formulas[j])))
            p = _lookup(params.lambda_nn, key, "lambda_nn", strict)
            if p is not None:
                neutral_pairs.append(
                    (i, j, float(cast(Any, p)), 1 if i == j else 2))
        for j in cations:
            for k in anions:
                p = _lookup(
                    params.zeta_g, (formulas[i], formulas[j], formulas[k]), "zeta_g", strict)
                if p is not None:
                    zetas.append((i, j, k, float(cast(Any, p))))

    # NOTE: Validate that all neutral interaction coefficients are finite
    if (
        any(not isfinite(p) for *_, p in zetas) or
        any(not isfinite(p) for _, _, p, _ in neutral_pairs)
    ):
        raise ValueError("Neutral interaction coefficients must be finite")

    # NOTE: Return the computed interaction terms along with neutral pairs and zetas
    return binary, pairs, triples, neutral_pairs, zetas

# ! ::: Excess Gibbs energy calculation for Pitzer model


def excess_gibbs_molal(
        m,
        charges,
        params,
        terms
):
    """
    Return Gex/(RT kg solvent), in mol/kg, for independent molalities. The excess Gibbs energy is defined as:

        Gex = f{G} + 2*m{c}*m{a}*B{ca} + m{c}*m{a}*Z*C{ca}

    Parameters
    ----------
    m : array-like
        Molalities of the components.
    charges : array-like
        Charges of the components.
    params : object
        Pitzer model parameters.
    terms : tuple
        Precomputed interaction terms.

    Returns
    -------
    float
        Excess Gibbs energy per kg solvent, in units of RT, for the given molalities.
    """
    # NOTE: Ionic strength of the solution
    I = anp.dot(m, charges * charges) / 2

    # NOTE: Total ionic charge of the solution
    Z = anp.dot(m, anp.abs(charges))

    # NOTE: Handle pure neutral systems separately
    # Pure neutral systems have I identically zero and no electrostatic term.
    if I > 0:
        root = anp.sqrt(I)

        # ! calculate f{G}
        result = -4 * params.A_phi * I / params.b * anp.log1p(params.b * root)
    else:
        root = 0.0
        result = anp.sum(m) * 0.0

    # NOTE: Extract precomputed interaction terms
    binary, pairs, triples, neutral_pairs, zetas = terms

    # NOTE: Binary interactions
    for i, j, p in binary:
        # ! B{ca} contribution
        B = p.beta0 + p.beta1 * _g(p.alpha1 * root)

        # check
        if p.beta2:
            B += p.beta2 * _g(p.alpha2 * root)

        # ! C{ca} contribution
        C = p.c_phi / (2 * sqrt(abs(charges[i] * charges[j])))

        # ! Add contributions to the result
        result += m[i]*m[j]*(2*B + Z*C)

    # NOTE: Pair interactions
    for i, j, theta in pairs:
        phi = theta
        if I > 0 and charges[i] != charges[j] and params.j_strategy == "pitzer_1975":
            factor = 6*params.A_phi*root
            ji, jj = charges[i], charges[j]
            phi += ji*jj/(4*I)*(_j(factor*ji*jj) - 0.5 *
                                _j(factor*ji*ji) - 0.5*_j(factor*jj*jj))
        result += 2*m[i]*m[j]*phi

    # NOTE: Triple interactions
    for i, j, k, p in triples:
        result += m[i]*m[j]*m[k]*p

    # NOTE: Neutral pair interactions
    for i, j, p, factor in neutral_pairs:
        result += factor*m[i]*m[j]*p

    # NOTE: Triple interactions
    for i, j, k, p in zetas:
        result += m[i]*m[j]*m[k]*p

    # NOTE: Return the computed excess Gibbs energy
    return result

# ! ::: Evaluate Gibbs energy for Pitzer model


def evaluate_gibbs(
        components: list[Component],
        molalities: Mapping[str, float],
        params: PitzerParameterSet,
        strict: bool = True,
        water_molar_mass: float = 0.01801528
):
    """
    Evaluate the excess Gibbs energy for a solution using the Pitzer model.

    Parameters
    ----------
    components : list
        List of chemical components in the solution.
    molalities : dict
        Dictionary of molalities for each component.
    params : object
        Pitzer model parameters.
    strict : bool, optional
        Whether to enforce strict validation of inputs (default is True).
    water_molar_mass : float, optional
        Molar mass of water in kg/mol (default is 0.01801528).

    Returns
    -------
    G : float
        Excess Gibbs energy per kg solvent, in units of RT.
    derivatives : np.ndarray
        Gradient of the excess Gibbs energy with respect to molalities.
    phi : float
        Osmotic coefficient.
    ln_aw : float
        Natural logarithm of the water activity.

    """
    # NOTE: Normalize components and molalities
    normalize_pitzer_components(components)
    values = normalize_molalities(components, molalities)

    # NOTE: Convert molalities to numpy array for further calculations
    m = np.array(
        [
            values[c.get_key("Formula-State")]
            for c in components
        ], dtype=float
    )

    # NOTE: Extract charges and check electroneutrality
    charges = np.array([c.get_net_charge() for c in components], dtype=float)
    charge = float(np.dot(m, charges))

    # check electroneutrality of the solution
    if abs(charge) > 1e-12 + 1e-10*np.dot(m, np.abs(charges)):
        raise ValueError(
            f"Pitzer ionic state is not electro-neutral: net molal charge = {charge:.6e}")

    # check validity of water molar mass
    if not isfinite(water_molar_mass) or water_molar_mass <= 0:
        raise ValueError("water_molar_mass must be finite and positive")

    # NOTE: Prepare terms for Gibbs energy calculation
    terms = prepare_terms(components, values, params, strict)
    total = float(sum(m))

    # check if total molality is zero
    if total == 0:
        G, derivatives, phi = 0.0, np.zeros(len(m)), 1.0
    else:
        # ! Define kernel function for Gibbs energy calculation
        def kernel(x): return excess_gibbs_molal(x, charges, params, terms)
        G = float(kernel(m))
        derivatives = gibbs_gradient(kernel, m)
        phi = 1 + (float(np.dot(m, derivatives)) - G)/total

    # NOTE: Compute water activity and return results
    ln_aw = -water_molar_mass*total*phi

    # return the computed Gibbs energy, derivatives, osmotic coefficient, and water activity
    return G, derivatives, phi, ln_aw
