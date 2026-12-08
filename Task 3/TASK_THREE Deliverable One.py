#TASK THREE - Can the plasma deliver?
import numpy as np
import matplotlib.pyplot as plt

######CONSTANTS######
MU0 = 4 * np.pi * 1e-7     # [H/m]
MeV = 1.602e-13            # [J]  1 MeV in joules   (D.12)
keV = 1.602e-16            # [J]  1 keV in joules   (D.12)
ATM = 1.013e5              # [Pa] 1 atmosphere      (D.12)

dE_fusion = 17.59          # MeV per D-T reaction
P_FUS = 500e6              # fusion power [W]
T_KEV = 14.0               # operating temperature from Task 1 [keV]
sigma_v = 2.3e-22          # D-T reactivity at 14 keV [m^3/s]  (D.5 table: 2.302e-22)

# ----------------------------------------------------------------------
# 1. RESULTS CARRIED FORWARD FROM TASK 2  (As = 500, f = 0.308)
#    Variant C had no allowed design in Task 2 (the inboard bore came out
#    negative), so it is set to None and skipped below.
# ----------------------------------------------------------------------
VARIANTS = {
    "A": {"name": "Conventional", "a": 1.098, "R0": 4.606,  "B0": 5.29},
    "B": {"name": "Long life",    "a": 2.008, "R0": 8.39,  "B0": 7.36},
    "C": {"name": "High field",   "a": 0.711, "R0": 3.556,  "B0": 1},
    "D": {"name": "Compact",      "a": 0.900, "R0": 4.498,   "B0": 15.84},
}


# ----------------------------------------------------------------------
# 2. FUNCTIONS
# ----------------------------------------------------------------------
def plasma_volume(R0, a):
    """Circular cross-section (D.10): Vp = 2 pi^2 R0 a^2  [m^3]"""
    return 2 * np.pi**2 * R0 * a**2


def expected(Vp, B0, T=T_KEV, P_fus=P_FUS):
    """Conditions the machine DEMANDS of its plasma (Deliverable 1).
    Vp [m^3], B0 [T], T [keV], P_fus [W]."""
    Sf = P_fus / Vp                                     # fusion power density [W/m^3]
    # Sf = nD nT <sv> dE  with nD = nT = n/2   ->   n = 2 sqrt(Sf / (<sv> dE))
    density = 2 * np.sqrt(Sf / (sigma_v * dE_fusion * MeV))   # [m^-3]
    pressure = 2 * density * T * keV                    # p = 2 n T  [Pa]
    beta = 2 * MU0 * pressure / B0**2                   # fraction
    return {
        "Sf": Sf,                                       # W/m^3
        "power_density_MW": Sf / 1e6,                   # MW/m^3
        "density": density / 1e20,                      # in units of 1e20 m^-3 (D.9)
        "pressure": pressure,                           # Pa
        "pressure_atm": pressure / ATM,                 # atm
        "beta": beta,                                   # fraction
        "beta_percent": beta * 100,                     # % (D.9 uses %)
    }


def plasma_current(a, B0, R0, q_star):
    """Conditions the plasma PERMITS (D.9).
    Current from q* = 2 pi a^2 B0 / (mu0 R0 I), with I in amperes, then
    converted to MA because the Troyon and Greenwald formulas need MA."""
    current_A = (2 * np.pi * a**2 * B0) / (MU0 * R0 * q_star)
    current = current_A / 1e6                           # [MA]
    return {
        "current": current,                             # MA
        "beta_limit": BETA_N * current / (a * B0),      # Troyon limit [%]
        "density_limit": current / (np.pi * a**2),      # Greenwald limit [1e20 m^-3]
    }


# ----------------------------------------------------------------------
# 3. DELIVERABLE 1 - ITER check, then demanded conditions
# ----------------------------------------------------------------------
print("ITER validation (quoted beta = 2.5 %):")
iter_need = expected(Vp=840.0, B0=5.3)
print(f"  power density = {iter_need['power_density_MW']:.3f} MW/m3, "
      f"n = {iter_need['density']:.3f}e20 m-3, "
      f"p = {iter_need['pressure']:.3g} Pa ({iter_need['pressure_atm']:.2f} atm), "
      f"beta = {iter_need['beta_percent']:.2f} %\n")

print("Deliverable 1 - what each variant's plasma needs:")
for name, v in VARIANTS.items():
    if v is None:
        print(f"  {name}: no allowed design from Task 2 - skipped")
        continue
    need = expected(plasma_volume(v["R0"], v["a"]), v["B0"])
    print(f"  {name}: Vp = {plasma_volume(v['R0'], v['a']):.1f} m3  "
          f"power density = {need['power_density_MW']:.3f} MW/m3  "
          f"n = {need['density']:.3f}e20 m-3  "
          f"p = {need['pressure']:.3g} Pa ({need['pressure_atm']:.2f} atm)  "
          f"beta = {need['beta_percent']:.2f} %")

