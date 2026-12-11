"""Molality and charge bookkeeping for Pitzer binary-electrolyte v1."""

from numpy.typing import ArrayLike

import numpy as np


CHARGE_BALANCE_ATOL = 1e-12


# ! ::: Binary electrolyte state construction
def build_binary_ion_molalities(
    salt_molality: float,
    nu_cation: int,
    nu_anion: int,
) -> np.ndarray:
    """
    Return cation/anion molalities from an analytical salt molality.

    Parameters
    ----------
    salt_molality : float
        Analytical molality of the salt.
    nu_cation : int
        Stoichiometric coefficient of the cation.
    nu_anion : int
        Stoichiometric coefficient of the anion.

    Returns
    -------
    np.ndarray
        Array of cation and anion molalities.
    """
    m = float(salt_molality)

    # check that the salt molality is finite and non-negative
    if not np.isfinite(m) or m < 0.0:
        raise ValueError("salt_molality must be finite and non-negative")

    # check that the stoichiometric coefficients are valid integers
    if not isinstance(nu_cation, int) or not isinstance(nu_anion, int):
        raise TypeError("stoichiometric coefficients must be integers")

    # check that the stoichiometric coefficients are positive
    if nu_cation <= 0 or nu_anion <= 0:
        raise ValueError("stoichiometric coefficients must be positive")

    # res
    return np.asarray([nu_cation * m, nu_anion * m], dtype=float)

# ! ::: Binary electrolyte charge calculations


def calc_net_charge(
        molalities: ArrayLike,
        charges: ArrayLike
) -> float:
    """
    Return the molality-weighted ionic charge for a binary ionic state.

    Parameters
    ----------
    molalities : ArrayLike
        Array of cation and anion molalities.
    charges : ArrayLike
        Array of cation and anion charges.

    Returns
    -------
    float
        Net charge of the binary ionic state.
    """
    m, z = _validate_vector_pair(molalities, charges)
    return float(np.dot(m, z))


# ! ::: Binary electrolyte electroneutrality validation
def validate_electroneutrality(
    molalities: ArrayLike,
    charges: ArrayLike,
    atol: float = CHARGE_BALANCE_ATOL,
) -> bool:
    """
    Require the molal ionic state to be electrically neutral.

    Parameters
    ----------
    molalities : ArrayLike
        Array of cation and anion molalities.
    charges : ArrayLike
        Array of cation and anion charges.
    atol : float, optional
        Absolute tolerance for charge neutrality check, by default CHARGE_BALANCE_ATOL.

    Returns
    -------
    bool
        True if the ionic state is electrically neutral within the specified tolerance.

    Raises
    ------
    ValueError
        If the ionic state is not electrically neutral within the specified tolerance.
    """
    charge = calc_net_charge(molalities, charges)
    if abs(charge) > atol:
        raise ValueError(
            "Pitzer binary electrolyte is not electrically neutral: "
            f"net charge = {charge:.6e}"
        )

    return True

# ! ::: Binary electrolyte ionic strength calculation


def calc_ionic_strength(
        molalities: ArrayLike,
        charges: ArrayLike
) -> float:
    """
    Return molal ionic strength ``I = 0.5 sum(m_i z_i^2)``.

    Parameters
    ----------
    molalities : ArrayLike
        Array of cation and anion molalities.
    charges : ArrayLike
        Array of cation and anion charges.

    Returns
    -------
    float
        Molal ionic strength of the binary ionic state.
    """
    # validate and convert molalities and charges to numpy arrays
    m, z = _validate_vector_pair(molalities, charges)
    return float(0.5 * np.sum(m * np.square(z)))

# ! ::: Binary electrolyte validation for Pitzer v1


def validate_binary_electrolyte_v1(
    charges: ArrayLike,
    stoichiometry: ArrayLike,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Validate the intentionally narrow Pitzer v1 binary-ion scope.

    Parameters
    ----------
    charges : ArrayLike
        Array of cation and anion charges.
    stoichiometry : ArrayLike
        Array of cation and anion stoichiometric coefficients.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        Validated and converted charges and stoichiometry arrays.
    """
    # to numpy arrays for validation and further processing
    raw_charges = np.asarray(charges, dtype=float)
    raw_stoichiometry = np.asarray(stoichiometry, dtype=float)

    # NOTE: check shape of charges and stoichiometry arrays
    if raw_charges.shape != (2,) or raw_stoichiometry.shape != (2,):
        raise ValueError("Pitzer v1 requires exactly one cation and one anion")

    # NOTE: check that charges and stoichiometry contain finite values and are integers
    if not np.all(np.isfinite(raw_charges)) or not np.all(np.isfinite(raw_stoichiometry)):
        raise ValueError("Pitzer v1 charges and stoichiometry must be finite")

    # NOTE: check that charges are integers
    if not np.all(raw_charges == np.floor(raw_charges)):
        raise ValueError("Pitzer v1 charges must be integers")

    # NOTE: check that stoichiometry contains integers
    if not np.all(raw_stoichiometry == np.floor(raw_stoichiometry)):
        raise ValueError("Pitzer v1 stoichiometry must contain integers")

    # convert to integer arrays for further validation
    z = raw_charges.astype(int)
    nu = raw_stoichiometry.astype(int)

    # NOTE: check that cation is positive and anion is negative
    if z[0] <= 0 or z[1] >= 0:
        raise ValueError(
            "Pitzer v1 requires charges ordered as [cation, anion]")

    # NOTE: check that stoichiometry contains positive integers
    if np.any(nu <= 0):
        raise ValueError(
            "Pitzer v1 stoichiometry must contain positive integers")

    # NOTE: check that charges are nonzero integers
    if abs(int(z[0])) != z[0] or abs(int(z[1])) != -z[1]:
        raise ValueError("Pitzer v1 charges must be nonzero integers")

    # NOTE: check for unsupported 2:2 electrolytes and require at least one monovalent ion
    # REVIEW: 2:2 electrolytes are not supported in Pitzer v1
    if abs(int(z[0])) == 2 and abs(int(z[1])) == 2:
        raise NotImplementedError(
            "Pitzer v1 does not support 2:2 electrolytes")

    # NOTE: require at least one monovalent ion
    if abs(int(z[0])) != 1 and abs(int(z[1])) != 1:
        raise NotImplementedError(
            "Pitzer v1 requires at least one monovalent ion")

    # NOTE: stoichiometry and charge must define a neutral dissociated salt.
    ion_molalities = nu.astype(float)
    validate_electroneutrality(ion_molalities, z)
    return z, nu

# ! ::: Vector pair validation for binary electrolytes


def _validate_vector_pair(
    molalities: ArrayLike,
    charges: ArrayLike,
) -> tuple[np.ndarray, np.ndarray]:
    # molalities
    m = np.asarray(molalities, dtype=float)
    # charges
    z = np.asarray(charges, dtype=float)

    # check shapes and validity of molalities and charges
    if m.shape != (2,) or z.shape != (2,):
        raise ValueError("Pitzer v1 requires exactly two ionic species")

    # check molalities
    if not np.all(np.isfinite(m)) or np.any(m < 0.0):
        raise ValueError("molalities must be finite and non-negative")

    # check charges
    if not np.all(np.isfinite(z)):
        raise ValueError("charges must be finite")

    # return validated molalities and charges
    return m, z
