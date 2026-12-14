"""Molality and charge bookkeeping for Pitzer binary-electrolyte v1."""
# import libs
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

    # check that the net charge is within the specified tolerance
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

# ! ::: Binary electrolytes validator


def validate_binary_electrolyte(
    charges: ArrayLike,
    stoichiometry: ArrayLike,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Validate a binary electrolyte for the Pitzer model.

    Parameters
    ----------
    charges : ArrayLike
        Array of charges for the cation and anion.
    stoichiometry : ArrayLike
        Array of stoichiometric coefficients for the cation and anion.

    Returns
    -------
    z : ndarray
        Array of validated integer charges.
    nu : ndarray
        Array of validated integer stoichiometry.

    Notes
    -----
    Charges and stoichiometry must define a neutral binary electrolyte as [cation, anion] with appropriate stoichiometry.
    """
    # Reject boolean inputs before numeric conversion
    for values in (charges, stoichiometry):
        if any(
            isinstance(v, (bool, np.bool_))
            for v in np.asarray(values, dtype=object).flat
        ):
            raise TypeError("Boolean values are not supported")

    # to numpy arrays for validation and further processing
    raw_charges = np.asarray(charges, dtype=float)
    raw_stoichiometry = np.asarray(stoichiometry, dtype=float)

    # NOTE: check shape of charges and stoichiometry arrays
    if (
        raw_charges.shape != (2,) or
        raw_stoichiometry.shape != (2,)
    ):
        raise ValueError(
            "Binary Pitzer model requires exactly one cation and one anion")

    # NOTE: check that charges and stoichiometry contain finite values and are integers
    if (
        not np.all(np.isfinite(raw_charges)) or
        not np.all(np.isfinite(raw_stoichiometry))
    ):
        raise ValueError("Pitzer charges and stoichiometry must be finite")

    # NOTE: check that charges are integers
    if not np.all(raw_charges == np.floor(raw_charges)):
        raise ValueError("Pitzer charges must be integers")

    # NOTE: check that stoichiometry contains integers
    if not np.all(raw_stoichiometry == np.floor(raw_stoichiometry)):
        raise ValueError("Pitzer stoichiometry must contain integers")

    # convert to integer arrays for further validation
    z = raw_charges.astype(int)
    nu = raw_stoichiometry.astype(int)

    # NOTE: check that cation is positive and anion is negative
    if z[0] <= 0 or z[1] >= 0:
        raise ValueError(
            "Pitzer requires charges ordered as [cation, anion]")

    # NOTE: check that stoichiometry contains positive integers
    if np.any(nu <= 0):
        raise ValueError(
            "Pitzer stoichiometry must contain positive integers")

    # NOTE: calculate the net charge of the binary electrolyte using stoichiometry and charges
    net_charge = (
        int(nu[0]) * int(z[0])
        + int(nu[1]) * int(z[1])
    )

    if net_charge != 0:
        raise ValueError(
            "Binary electrolyte stoichiometry must be "
            f"electro-neutral: net charge = {net_charge}"
        )

    return z, nu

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

    Notes
    -----
    - Pitzer v1 requires at least one monovalent ion.
    - The charges must be ordered as [cation, anion].
    - The stoichiometry must define a neutral dissociated salt.
    """
    z, nu = validate_binary_electrolyte(
        charges=charges,
        stoichiometry=stoichiometry,
    )

    # NOTE: Apply formulation-specific restriction
    if np.all(np.abs(z) != 1):
        raise NotImplementedError(
            "Pitzer v1 requires at least one monovalent ion"
        )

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
