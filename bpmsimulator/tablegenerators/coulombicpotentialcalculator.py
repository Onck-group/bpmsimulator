# -*- coding: utf-8 -*-
"""
Calculate coulombic non-bonded potentials based on ion strength for different functional forms.

:Authors:
    Mark Driver <mdd31>
    Saber Shakibi <sbr-shakibi>
"""

import logging
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def coulomb_energy_array(ion_conc, temperature, r_coord_array, sigmoidal=True,r0=0.3,r0_extrapolation=False):
    """"""
    kappa = kappa_calc(ion_conc, temperature)
    if sigmoidal:
        return [
            coulombic_debye_huckel_sigmoidal_potential(r, kappa,r0=r0,r0_extrapolation=r0_extrapolation) for r in r_coord_array
        ]
    else:
        return [coulombic_debye_huckel_potential(r, kappa,r0=r0) for r in r_coord_array]


def coulomb_force_array(ion_conc, temperature, r_coord_array, sigmoidal=True,r0=0.3,r0_extrapolation=False):
    """"""
    coulomb_energies = coulomb_energy_array(
        ion_conc, temperature, r_coord_array, sigmoidal=sigmoidal,r0=r0,r0_extrapolation=r0_extrapolation
    )
    return coulombic_numerical_potential_force(coulomb_energies,r0=r0,r0_extrapolation=r0_extrapolation)


def kappa_calc(c=150, T=300):
    """
    Calculates the kappa factor in the Debye-Huckel term in the electrostatics.
    Assumes a standard value of 150mM ionic strength (i.e. 150mM monovalent salt) and T=300K
    """

    e_0 = 8.85418781 * 10**-12  # Calculate kappa as a function of concentration and T
    k_b = 1.38064853 * 10**-23
    e = 1.60217662 * 10**-19
    N_A = 6.02214076 * 10**23
    e_r = 78

    I = c
    d = ((e_0 * e_r * k_b * T) / (2 * N_A * (e**2) * I)) ** (0.5)
    k = (d * 10**9) ** -1

    return k


def coulombic_debye_huckel_sigmoidal_potential(r, k,r0=0.3,r0_extrapolation=False):
    """Coloumbic potential energy function for 1BPA.

    A Debye-Huckel potential with a sigmoidal weighting function.

    Parameters
    ----------
    r : TYPE
        DESCRIPTION.
    k : TYPE
        DESCRIPTION.

    Returns
    -------
    f : TYPE
        DESCRIPTION.

    """
    S_s = 1.0

    z = 0.25
    if r >= r0:
        frac1 = (r**2) / (z**2)  # Calculate sigmoidal function
        frac2 = (np.exp(r / z)) / ((np.exp(r / z) - 1) ** 2)
        e_r = S_s * (1 - frac1 * frac2)

        f = (e_r * r) ** (-1) * np.exp(-k * r)  # Calculate modified Coulomb potential
    else:
        if not r0_extrapolation:
            f = 0.0
        else:
            
            # Using a finite difference approach for calculating gradient of potential at r0
            dr   = 0.002 # step size for tabulated xvg file
            frac1 = (r0**2) / (z**2)
            frac2 = (np.exp(r0 / z)) / ((np.exp(r0 / z) - 1) ** 2)
            e_r = S_s * (1 - frac1 * frac2)
            f_r0 = (e_r * r0) ** (-1) * np.exp(-k * r0)  

            frac1 = ((r0+dr)**2) / (z**2)
            frac2 = (np.exp((r0+dr) / z)) / ((np.exp((r0+dr) / z) - 1) ** 2)
            e_r = S_s * (1 - frac1 * frac2)
            f_r0_dr = (e_r * (r0+dr)) ** (-1) * np.exp(-k * (r0+dr))  
            
            df_dr = (f_r0_dr-f_r0)/dr
            
            f = f_r0 + df_dr*(r-r0)

    return f


def coulombic_debye_huckel_potential(r, k,r0=0.3):
    """Coloumbic potential energy function.

    A  Debye-Huckel potential, used for the Best model.

    Parameters
    ----------
    r : TYPE
        DESCRIPTION.
    k : TYPE
        DESCRIPTION.

    Returns
    -------
    f : TYPE
        DESCRIPTION.

    """
    S_s = 1.0

    z = 0.25
    if r >= r0:
        e_r = S_s

        f = (e_r * r) ** (-1) * np.exp(-k * r)  # Calculate modified Coulomb potential
    else:
        f = 0.0
    return f


def coulombic_numerical_potential_force(flist,r0=0.3,r0_extrapolation=False):
    """Numerical derivative of coloumbic energy.

    Parameters
    ----------
    flist : TYPE
        DESCRIPTION.

    Returns
    -------
    dz : TYPE
        DESCRIPTION.

    """
    dy = np.diff(flist) / 0.002  # Calculate derivative of f using numpy.
    dy = np.ndarray.tolist(dy)

    dy.append(dy[len(dy) - 1])
    if not r0_extrapolation:
        jump_index = int(r0/0.002)-1
        if len(dy) > jump_index:
            dy[
                jump_index
            ] = 0  # Repairs a mistake made by np.diff algorithm. Related to discontinuity of electrostatic potential.
        
    dz = []
    for i in dy:
        dz.append(-i)

    return dz
