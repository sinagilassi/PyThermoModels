"""Calculate binary Pitzer properties for a two-alpha electrolyte.

MgSO4 is treated as fully dissociated into Mg2+ and SO4 2-. The parameter
values are illustrative; use a validated, temperature-specific parameter set
for quantitative work. This model does not calculate ion pairing or speciation.
"""

from rich import print

from pyThermoModels.activity.pitzer import Pitzer


# SECTION: MgSO4 -> Mg2+ + SO4 2-
# Molality is expressed per kilogram of water. Charges and stoichiometric
# coefficients are ordered as [cation, anion].
temperature = [298.15, "K"]
salt_molality = 0.1  # mol/kg water
charges = [2, -2]
stoichiometry = [1, 1]


# SECTION: Illustrative parameters at the specified temperature
# Both beta2 and alpha1 must be explicit for two multivalent ions; a nonzero
# beta2 also requires alpha2. The two alpha terms describe separate decays.
parameters = {
    "beta0": 0.22,
    "beta1": 1.5,
    "beta2": -0.04,
    "c_phi": 0.005,
    "alpha1": 1.4,
    "alpha2": 12.0,
    "A_phi": 0.392,
    "b": 1.2,
}


# SECTION: Calculate mean ionic activity and solvent properties
model = Pitzer(["Mg{2+}", "SO4{2-}"], formulation="binary_pitzer")
result, details = model.cal(
    {
        "temperature": temperature,
        "salt_molality": salt_molality,
        "charges": charges,
        "stoichiometry": stoichiometry,
        **parameters,
    }
)

# The result is the mean ionic activity coefficient. Details also include
# ionic strength, osmotic coefficient, water activity, and resolved parameters.
print(result)
print(details)
