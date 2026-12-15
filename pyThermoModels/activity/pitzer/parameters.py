# import libs
from collections.abc import Mapping
from dataclasses import dataclass, field
from math import isfinite

# SECTION: Pitzer Binary Parameters


@dataclass(frozen=True)
class PitzerBinaryParameters:
    """
    Temperature-specific parameters for a general binary Pitzer electrolyte.

    Support both single-alpha and double-alpha formulations.

    Attributes
    ----------
    beta0: float
        The Pitzer beta parameter for the binary electrolyte interaction.
    beta1: float
        The Pitzer beta1 parameter for the binary electrolyte interaction.
    beta2: float
        The Pitzer beta2 parameter for the binary electrolyte interaction.
    c_phi: float
        The Pitzer c_phi parameter for the binary electrolyte interaction.
    alpha1: float
        The Pitzer alpha1 parameter for the binary electrolyte interaction.
    alpha2: float | None
        The Pitzer alpha2 parameter for the binary electrolyte interaction, required when beta2 is non-zero.
    A_phi: float
        Debye–Hückel osmotic coefficient parameter, default is 0.3915.
    b: float
        Debye–Hückel model constant, default is 1.2.
    """

    beta0: float
    beta1: float
    c_phi: float

    beta2: float = 0.0
    alpha1: float = 2.0
    alpha2: float | None = None

    A_phi: float = 0.3915
    b: float = 1.2

    def __post_init__(self) -> None:
        # Validate finite parameters
        for name in (
            "beta0",
            "beta1",
            "beta2",
            "c_phi",
            "alpha1",
            "A_phi",
            "b",
        ):
            value = float(getattr(self, name))

            if not isfinite(value):
                raise ValueError(f"{name} must be finite")

            object.__setattr__(self, name, value)

        # NOTE: Validate positive parameters
        for name in ("alpha1", "A_phi", "b"):
            if getattr(self, name) <= 0.0:
                raise ValueError(f"{name} must be positive")

        # NOTE: Validate optional alpha2
        if self.alpha2 is not None:
            alpha2 = float(self.alpha2)

            if not isfinite(alpha2) or alpha2 <= 0.0:
                raise ValueError(
                    "alpha2 must be finite and positive"
                )

            object.__setattr__(self, "alpha2", alpha2)

        # NOTE: Require alpha2 when beta2 is nonzero
        if (
            self.beta2 != 0.0 and
            self.alpha2 is None
        ):
            raise ValueError(
                "alpha2 must be supplied when beta2 is non-zero"
            )


# ! extract Pitzer binary parameters
def _extract_pitzer_binary_parameters(
        model_input: Mapping
) -> PitzerBinaryParameters:
    # Validate required parameters
    for name in ("beta0", "beta1", "c_phi"):
        if model_input.get(name) is None:
            raise ValueError(
                f"{name} must be provided in model_input"
            )

    return PitzerBinaryParameters(
        beta0=model_input["beta0"],
        beta1=model_input["beta1"],
        beta2=model_input.get("beta2", 0.0),  # for multivalent ions
        c_phi=model_input["c_phi"],

        alpha1=model_input.get(
            "alpha1",
            model_input.get("alpha", 2.0),
        ),
        alpha2=model_input.get("alpha2"),  # for multivalent ions

        A_phi=model_input.get("A_phi", 0.3915),
        b=model_input.get("b", 1.2),
    )


# SECTION: Multi-Component Pitzer v2 parameter containers
@dataclass(frozen=True)
class PitzerMultiComponentBinaryParameters:
    """Temperature-specific cation--anion parameters for Pitzer v2.

    ``alpha2`` is required only when ``beta2`` is non-zero.  The parameters
    are deliberately supplied by the caller; database/source resolution is a
    separate concern from the numerical Pitzer formulation.
    """

    beta0: float
    beta1: float = 0.0
    beta2: float = 0.0
    c_phi: float = 0.0
    alpha1: float = 2.0
    alpha2: float | None = None

    def __post_init__(self) -> None:
        # ! Parameters must be finite before they enter the equation kernels.
        for name in ("beta0", "beta1", "beta2", "c_phi", "alpha1"):
            value = float(getattr(self, name))
            if not isfinite(value):
                raise ValueError(f"{name} must be finite")
            object.__setattr__(self, name, value)
        if self.alpha1 <= 0.0:
            raise ValueError("alpha1 must be positive")
        if self.alpha2 is not None:
            alpha2 = float(self.alpha2)
            if not isfinite(alpha2) or alpha2 <= 0.0:
                raise ValueError("alpha2 must be finite and positive")
            object.__setattr__(self, "alpha2", alpha2)
        if self.beta2 != 0.0 and self.alpha2 is None:
            raise ValueError("alpha2 must be supplied when beta2 is non-zero")


@dataclass(frozen=True)
class PitzerThetaParameter:
    """Same-sign unlike-ion Pitzer theta interaction parameter."""

    theta: float

    def __post_init__(self) -> None:
        if not isfinite(float(self.theta)):
            raise ValueError("theta must be finite")
        object.__setattr__(self, "theta", float(self.theta))


@dataclass(frozen=True)
class PitzerPsiParameter:
    """Three-ion Pitzer psi interaction parameter."""

    psi: float

    def __post_init__(self) -> None:
        if not isfinite(float(self.psi)):
            raise ValueError("psi must be finite")
        object.__setattr__(self, "psi", float(self.psi))


@dataclass(frozen=True)
class PitzerParameterSet:
    """
    Explicit parameter source for one multi-component Pitzer calculation.

    Attributes
    ----------
    A_phi: float
        Debye–Hückel osmotic coefficient parameter.
    b: float
        Debye–Hückel model constant.
    binary: Mapping
        Cation–anion interactions.
    theta: Mapping
        Interactions between different ions of the same sign.
    psi_cc_a: Mapping
        Two different cations and one anion interaction parameters.
    psi_c_aa: Mapping
        One cation and two different anions interaction parameters.
    lambda_ni: Mapping, optional
        Neutral species–ion interactions, default is empty.
    lambda_nn: Mapping, optional
        Neutral species–neutral species interactions, default is empty.
    zeta_g: Mapping, optional
        Neutral species–cation–anion interactions, default is empty.
    j_strategy: str, optional
        Strategy for electrostatic mixing calculations, default is None.
    convention_id: str, optional
        Identifies the implemented mathematical convention, default is "PITZER_GEX_CANONICAL_V1".
    provenance: Mapping, optional
        Parameter source information, default is empty.
    """

    A_phi: float
    b: float
    binary: Mapping
    theta: Mapping
    psi_cc_a: Mapping
    psi_c_aa: Mapping
    lambda_ni: Mapping = field(default_factory=dict)
    lambda_nn: Mapping = field(default_factory=dict)
    zeta_g: Mapping = field(default_factory=dict)
    j_strategy: str | None = None
    convention_id: str = "PITZER_GEX_CANONICAL_V1"
    provenance: Mapping = field(default_factory=dict)

    def __post_init__(self) -> None:
        # NOTE: Mappings use Formula-based canonical interaction identities.
        for name in ("A_phi", "b"):
            value = float(getattr(self, name))
            if not isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be finite and positive")
            object.__setattr__(self, name, value)

        # check convention ID
        if self.convention_id != "PITZER_GEX_CANONICAL_V1":
            raise ValueError("Unsupported Pitzer interaction convention")

        # check J strategy
        if self.j_strategy not in (None, "pitzer_1975", "reduced_no_electrostatic_mixing"):
            raise ValueError("Unsupported Pitzer J strategy")

        # check mappings
        for name in ("binary", "theta", "psi_cc_a", "psi_c_aa", "lambda_ni", "lambda_nn", "zeta_g", "provenance"):
            if not isinstance(getattr(self, name), Mapping):
                raise TypeError(f"{name} must be a mapping")
