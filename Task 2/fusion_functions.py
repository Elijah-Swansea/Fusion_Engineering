import numpy as np
import matplotlib.pyplot as plt
import scipy as sc
import pandas as pd

# Constants
ks = [-60.4593, 6.1371, -0.8609, 0.0356, -0.0045]
T_min = 2  #[keV]
T_max = 50 #[keV]

# Atomic masses (u)
mass_D = 2.014102
mass_T = 3.016049
mass_He4 = 4.002602
mass_Li6 = 6.015123
mass_Li7 = 7.016003
mass_Be9 = 9.012183
mass_n = 1.008665
u = 1.660539e-27 #[kg]

# Thermal conversion efficiency
thermal_eff = 0.4

# Electron-volt energy
eV = 1.602e-19 #[J]
MeV = 1.602e-13 #[J]

# Speed of light
c = 299792458 #[m/s]

# Avogadro Constant
N_A = 6.022e23 #[/mol]
M_T = 3.016 #[g/mol] Molar mass of tritium

# Pressure conversion
atm = 101300 #[Pa]

# Atomic Constants
barn = 1e-28 #[m]
mu0 = 1.2566e-6 #[H/m]

# Number Densities
N_be = 1.2e29  #[m^-3]
N_li7 = 4.5e28 #[m^-3]
N_li6 = 5.0e28 #[m^-3]

# Cross sections
sig_be = 0.6  #[barn]
sig_li7 = 1.0 #[barn]
sig_li6 = 950 #[barn]

# --------------------------
# Reactor variant values
# --------------------------

# B_max [T] for reactor [1,2,3,4]
B_maxs = [13, 13, 23, 23]

# sig_max [MPa] for reactor [1,2,3,4]
sig_maxs = [300, 300, 600, 600]

# J_max [MA m^-2] for reactor [1,2,3,4]
J_maxs = [20, 20, 40, 40]

# L_W^{max} [MW m^-2] for reactor [1,2,3,4]
Lw_maxs = [2.0, 0.6, 4.0, 2.5] 


# Functions

def mass_deficit(reactant_mass, product_mass):
    """Returns the difference between the mass of the reactants and products.
    """
    return reactant_mass - product_mass

def mass_energy(mass_deficit:float, u_mass:bool=True):
    """Returns the energy released from a given mass deficit. u_mass toggles if the energy is given in MeV (True)
    or J (False).
    """
    if u_mass == 1:
        return mass_deficit * 931.494
    elif u_mass == 0:
        return (mass_deficit * u) * c**2
    else:
        raise TypeError("u_mass expected a bool value, but was not given one!")

def v_from_conservation(Q:float, mass_A:float, mass_B:float, u_mass:bool=True):
    """Returns the velocity [m/s] for object A if it has its energy and momentum split with another object B,
    where all physical quantities are conserved.
    If u_mass is true, inputted energy is in MeV and inputted mass is in u. Set to false for J and kg.

    Q : Kinetic energy to conserve
    mass_A : Mass of object A
    mass_B : Mass of object B
    """
    if u_mass == 1:
        return ((2*(Q*MeV)*mass_B)/(u*(mass_A**2 + mass_A*mass_B)))**0.5
    elif u_mass == 0:
        return ((2*Q*mass_B)/(mass_A**2 + mass_A*mass_B))**0.5
    else:
        raise TypeError("u_mass expected a bool value, but was not given one!")

def kinetic_energy(mass:float, velocity:float, E_MeV:bool=True):
    """Returns the velocity for object A if it has its energy and momentum split with another object B,
    where all physical quantities are conserved.
    Can return energy in MeV or J by toggling the bool 'E_MeV' True or False.
    """
    E_k = 0.5 * mass * velocity**2

    if E_MeV == 1:
        return E_k / MeV
    elif E_MeV == 0:
        return E_k
    else:
        raise TypeError("E_MeV expected a bool value, but was not given one!")

def reactivity(ki, T, lower_bound=0, upper_bound=5):
    """Returns the D-T fusion reactivity, <ov>, using the equation: exp(sum[ki(lnT)^i]).
    T [keV]
    <ov> [m^3/s]
    """
    tot_sum = 0
    for i in range(lower_bound, upper_bound, 1):
        tot_sum += ki[i]*np.log(T)**i
    
    return np.exp(tot_sum)

def reactivity_ratio(ov, T):
    """Calculates the ratio between reactivity and T^2."""
    return ov/T**2

def find_constant_K(T:float, P_fus:float, DT_energy:float, reactivity:float, Pa:bool=True):
    """Returns the value of the constant K for p(V)^0.5 at temperature T.
    Pa toggles returning in units of Pa or atm (True or False).
    T : Temperature [keV]
    P_fus : Fusion power [MW]
    DT_energy : Energy released per D-T reaction [MeV]
    reactivity : D-T reactivity [m^3/s]
    """
    if Pa == 1:
        return 4*T*(P_fus/(DT_energy*reactivity))**0.5 * 4.0025e-7
    elif Pa == 0:
        return 4*T*(P_fus/(DT_energy*reactivity))**0.5 * 4.0025e-7 / atm
    else:
        raise TypeError("Pa expected a bool value, but was not given one!")


def mfp(N, cross_section, fraction=0):
    """Returns the mean free path using 1/(N*cross_section). If fraction is non zero it is taken into
    account automatically to alter the number density, N. Values expected to be given in [m]."""
    if fraction == 0:
        return 1/(N*cross_section)
    elif fraction > 0 and fraction <= 1:
        return 1/(fraction*N*cross_section)
    else:
        raise ValueError("Inputted fraction is not in the range (0 -> 1)!")

def find_x_sh(lamb_sd, As):
    """Returns the value of the shield thickness [m], for a given slowing down mean free path [m]
    and attenuation factor.
    """
    return lamb_sd * np.log(As)

def find_b(lamb_mult, xsh, lamb_br):
    """Returns the breeding blanket's radial thickness [m] by summing the 3 inputs [m]."""
    return lamb_mult + xsh + lamb_br

def R0a(Pn, Lwmax):
    """Returns the fixed product between 'R_0' and 'a'. Calculated using the 
    neutron power and max power density. Expecting both values to be given in [MW]."""
    return Pn/(4*np.pi**2 * Lwmax)

def inv_aspect_ratio(R_0, a):
    """Returns the inverse aspect ratio defined as epsilon = a/R_0"""
    return a/R_0

def balance_fixedprod(aspect_ratio, fixed_product):
    """Finds the values of 'a' and 'R_0' based on a given aspect ratio a/R_0 and their fixed product."""
    R_0 = (fixed_product/aspect_ratio)**0.5
    a = aspect_ratio * R_0
    return R_0, a

def alpha(B_max, sig_max):
    """Returns the dimensionless variable alpha defined as (B_max^2)/(4*mu_0*sig_max).
    B_max expected in T. sig_max expected in MPa.
    """
    return (B_max**2)/(4*mu0*sig_max*1e6)

def c_J(B_max, J_max):
    """Returns the value of the winding pack thickness for a given max B field and current.
    B_max expected in T. J_max expected in MA m^-2.
    """
    return B_max/(mu0*J_max*1e6)

def c_M(a, b, B_max, sig_max):
    """Returns the coil structural thickness.
    a,b expected in m. B_max expected in T. sig_max expected in MPa.
    """
    alp = alpha(B_max=B_max, sig_max=sig_max)
    return (2*alp*(a+b))/(1-alp)

def find_R0(P_n, Lw_max, a):
    """Returns the value of R0 based on the equation R0 = P_n/(4*pi**2*Lw_max*a)"""
    return P_n/(4*np.pi**2*Lw_max*a)

def find_c(B_max, J_max, sig_max, a, b):
    """Calls the functions c_J() and c_M() then sums their products to find c."""
    return c_J(B_max, J_max) + c_M(a, b, B_max, sig_max)

def find_B0(B_max, R0, a, b):
    """Returns the solution to the equation B_max(1-(a+b)/R0)"""
    return B_max * (1 - (a+b)/R0)

def find_Vcomplex(R0, a, b, c):
    """Returns the solution to the equation 2*pi**2 * R0 * (a+b+c)**2"""
    return 2*np.pi**2 * R0 * (a+b+c)**2

def find_Vp(R0, a):
    """Returns the plasma volume from the equations Vp = 2*pi**2 * R0 * a**2"""
    return 2*np.pi**2 * R0 * a**2

def cost_func(Vcomplex, P_E):
    """Returns the ratio between Vcomplex and P_E."""
    return Vcomplex/P_E

def find_variables(a, B_max, J_max, b, sig_max, Lw_max, P_n, P_E):
    """One function that runs the following functions, returning all of their outputs.
    find_c()
    find_R0()
    find_B0()
    inv_aspect_ratio()
    find_Vcomplex()
    find_Vp()
    cost_func()
    """
    c = find_c(B_max, J_max, sig_max, a, b)
    R0 = find_R0(P_n, Lw_max, a)
    B0 = find_B0(B_max, R0, a, b)
    epsilon = inv_aspect_ratio(R0, a)
    Vcomp = find_Vcomplex(R0, a, b, c)
    Vp = find_Vp(R0, a)
    F = cost_func(Vcomp, P_E)

    return R0, c, B0, epsilon, Vcomp, Vp, F

def allowable_stress(sig_max, f=0):
    """Returns the effective allowable stress for a given max stress and fraction.
    Default is f=0.
    """
    return sig_max * (1 - f)

def minimise_F(R0a, Bmax, Jmax, Lwmax, sigma, P_n, P_E, b):
    """Minimises the value of the cost function for a reactor, plots cost function against 'a' and gives 
    reactor parameters for that minimised F.
    """
    a_range = np.linspace(0.05,R0a,10000)

    R0, c, B0, epsilon, Vcomp, Vp, F = find_variables(a_range, Bmax, Jmax, b, sigma, Lwmax, P_n, P_E)
    inboard_bore = R0 - a_range - b - c

    # Remove entries that do not conform to bore and aspect ratio limits
    valid_mask = (epsilon >= 0.2) & (epsilon <= 0.5) & (inboard_bore >= 0.3)

    a_valid = a_range[valid_mask]
    R0_valid = R0[valid_mask]
    c_valid = c[valid_mask]
    B0_valid = B0[valid_mask]
    epsilon_valid = epsilon[valid_mask]
    Vcomp_valid = Vcomp[valid_mask]
    Vp_valid = Vp[valid_mask]
    F_valid = F[valid_mask]

    # Find the minimum value of F
    if len(F_valid) == 0:
        print("No values lie within the constraints set!")
        return 0, 0, 0, 0, 0, 0, 0, 0
        
    else:
        min_index = np.argmin(F_valid)
        F_min = F_valid[min_index]
        a_min = a_valid[min_index]

        # Find all parameter values at the minimum cost function point
        R0_min, c_min, B0_min, eps_min, Vcomp_min, Vp_min, F_min = find_variables(a_min, Bmax, Jmax, b, sigma, Lwmax, P_n, P_E)
        inboard_bore_min = R0_min - a_min - b - c_min
        
        return F_min, a_min, R0_min, c_min, B0_min, eps_min, Vp_min, inboard_bore_min


    # Temp functions
def Sf(P_fus, V_p):
    """Returns the fusion power density for a given fusion power and volume."""
    return P_fus/V_p

def volavg_density(S_f, reactivity, DT_energy):
    """Calculates the volume averaged electron density. Given in m^-3."""
    return ((4*S_f)/(reactivity*DT_energy))**0.5

def plasma_pressure(nbar, T, unit="Pa"):
    """Returns the plasma pressure using the equation p = 2*nbar*T.
    Give the unit 'Pa' or 'atm' for the function to return the pressure in the specified unit."""

    T_J = T * 1.602e-16
    p = 2 * nbar * T_J
    
    if unit == "Pa":
        return p
    elif unit == "atm":
        return p / 101325
    else:
        raise ValueError("unit expected input 'Pa' or 'atm' but got neither!")

def pressure_ratio(B0, p):
    """Returns the ratio between plasma pressure, p, and magnetic pressure, B0."""
    return (2*mu0*p)/B0**2

def plasma_conditions(P_fus, V_p, reactivity, DT_energy, T, B0):
    """Processes the following functions the find the plasma conditions demanded by a machine. The results are 
    then printed.
    Sf()
    volavg_density()
    plasma_pressure()
    pressure_ratio()
    """

    S_f = Sf(P_fus, V_p) * 1e6
    nbar = volavg_density(S_f, reactivity, DT_energy)
    p_Pa = plasma_pressure(nbar, T, "Pa")
    p_atm = plasma_pressure(nbar, T, "atm")
    beta = pressure_ratio(B0, p_Pa)

    print(f"Fusion power density = {S_f:.2f} MW/m^3\nVolume averaged density = {nbar:.2e} m^-3")
    print(f"Plasma pressure = {p_Pa:.2e} Pa | {p_atm:.2f} atm\nBeta value = {(beta*100):.2f} %")

    return S_f, nbar/1e20, p_Pa, beta

def stable_current(a, B0, R0, q_star):
    """Returns the stable current for a reactor setup using a rearranged eq(1) from Task 3 notebook."""

    return (2*np.pi*a**2 * B0)/(mu0*R0*q_star)

def troyon(beta_N, I, a, B0):
    """Returns the Troyon limit. Everything given in SI units, I is converted automatically to [MA]."""
    return (beta_N*(I/1e6))/(a*B0)

def greenwald(I, a):
    """Returns the Greenwald limit. Everything given in SI units, I is converted automatically to [MA]."""
    return (I/1e6)/(np.pi * a**2)

def ratio(a,b):
    """Returns the ratio between the two inputs: a/b."""
    return a/b