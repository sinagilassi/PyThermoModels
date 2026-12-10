# import libs
from pyreactlab_core.models.reaction import Reaction
from pythermodb_settings.models import Component
from pyThermoModels.activity.pitzer import Pitzer
from rich import print

# NaCl dissolved in water
# NaCl -> Na{+} + Cl{-}
# SECTION: Reaction Definition
NaCl = Component(
    name="Sodium Chloride",
    formula="NaCl",
    state="s"
)
Na = Component(
    name="Sodium ion",
    formula="Na{+}",
    state="aq"
)
Cl = Component(
    name="Chloride ion",
    formula="Cl{-}",
    state="aq"
)

# reaction
NaCl_dissolution_reaction = Reaction(
    name="NaCl Dissolution",
    reaction="NaCl(s) => Na{+}(aq) + Cl{-}(aq)",
    components=[NaCl, Na, Cl]
)

# SECTION: Inputs
# temperature [K]
T = 298.15
# pressure [Pa]
P = 101325.0
# molality [mol/kg solvent]
m = 1.0
# cation charge
z_c = 1
# anion charge
z_a = -1
# cation stoichiometric coefficient
v_c = 1
# anion stoichiometric coefficient
v_a = 1
# H2O molecular weight [kg/mol]
MW_H2O = 0.01801528

# NOTE: Parameters for the Pitzer activity model
# Debye-Hückel constant
# [kg/mol]^0.5
A_phi = 0.392
# electrostatic parameter
# [kg/mol]^0.5
b = 1.2

# NOTE: Binary parameters
# beta 0 [kg/mol]
beta_0 = 0.0765
# beta 1 [kg/mol]
beta_1 = 0.2664
# beta 2 [kg/mol]
beta_2 = 0.0
# decay parameter [kg/mol]^0.5
alpha = 2.0
# higher-order parameters [kg/mol]^2
C_phi = 0.00127


# SECTION: Direct parameters for the documented 298.15 K NaCl regression.
model = Pitzer(["Na+", "Cl-"])
result, details = model.cal(
    {
        "temperature": [T, "K"],
        "salt_molality": m,
        "charges": [z_c, z_a],
        "stoichiometry": [v_c, v_a],
        "beta0": beta_0,
        "beta1": beta_1,
        "beta2": beta_2,
        "c_phi": C_phi,
        "alpha": alpha,
        "A_phi": A_phi,
        "b": b,
    }
)

# NOTE: Pitzer v1 reports only gamma_pm, never individual-ion coefficients.
print(result)
print(details)
