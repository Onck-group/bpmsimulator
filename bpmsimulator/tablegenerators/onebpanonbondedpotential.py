# -*- coding: utf-8 -*-
"""
Create tabulated non bonded potentials for the 1BPA method, based on ion strength.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_non_bonded_potential_file(filename, ion_conc, temperature, sigma):
    ""
    potential_file_contents = generate_potentials(ion_conc, temperature, sigma)
    with open(filename, "w") as out_file:
        out_file.write(potential_file_contents)

def create_catpi_potential_file(filename, ion_conc, temperature, sigma):
    ""
    potential_file_contents = generate_catpi_potentials(ion_conc, temperature, sigma)
    with open(filename, "w") as out_file:
        out_file.write(potential_file_contents)


def generate_potentials(ion_conc, temperature, sigma):
    ""
    r_coords_array = r_coords()
    coulomb_energy = coulomb_energy_array(ion_conc, temperature, r_coords_array)
    coulomb_force = coulomb_force_array(ion_conc, temperature, r_coords_array)
    disp6_energy  = dispersion6_energy_array(r_coords_array, sigma)
    disp6_force = dispersion6_force_array(r_coords_array, sigma)
    disp12_energy = dispersion12_energy_array(r_coords_array, sigma)
    disp12_force = dispersion12_force_array(r_coords_array, sigma)
    file_lines = []
    for i, r_coord in enumerate(r_coords_array):
        line_contents = "{:E}  {:E}  {:E}  {:E}  {:E}  {:E}  {:E} ".format(r_coord,
                                                                           coulomb_energy[i],
                                                                           coulomb_force[i],
                                                                           disp6_energy[i],
                                                                           disp6_force[i],
                                                                           disp12_energy[i],
                                                                           disp12_force[i])
        file_lines.append(line_contents)
    return "\n".join(file_lines) +"\n"

def generate_catpi_potentials(ion_conc, temperature, sigma):
    ""
    r_coords_array = r_coords()
    coulomb_energy = coulomb_energy_array(ion_conc, temperature, r_coords_array)
    coulomb_force = coulomb_force_array(ion_conc, temperature, r_coords_array)
    disp6_energy  = cation_pi_dispersion6_energy_array(r_coords_array, sigma)
    disp6_force = cation_pi_dispersion6_force_array(r_coords_array, sigma)
    disp12_energy = cation_pi_dispersion12_energy_array(r_coords_array, sigma)
    disp12_force = cation_pi_dispersion12_force_array(r_coords_array, sigma)
    file_lines = []
    for i, r_coord in enumerate(r_coords_array):
        line_contents = "{:E}  {:E}  {:E}  {:E}  {:E}  {:E}  {:E} ".format(r_coord,
                                                                           coulomb_energy[i],
                                                                           coulomb_force[i],
                                                                           disp6_energy[i],
                                                                           disp6_force[i],
                                                                           disp12_energy[i],
                                                                           disp12_force[i])
        file_lines.append(line_contents)
    return "\n".join(file_lines) +"\n"

def r_coords():
    ""
    return np.arange(0, 3001*0.002, 0.002)

def coulomb_energy_array(ion_conc, temperature, r_coord_array):
    ""
    kappa = ioncalc(ion_conc, temperature)
    return [f(r, kappa) for r in r_coord_array]
    
def coulomb_force_array(ion_conc, temperature, r_coord_array):
    ""
    return df(coulomb_energy_array(ion_conc, temperature, r_coord_array))

def dispersion6_energy_array(r_coord_array, sigma):
    ""
    return [g_ali(r, sigma) for r in r_coord_array]

def dispersion6_force_array(r_coord_array, sigma):
    ""
    return [dg_ali(r, sigma) for r in r_coord_array]
    
def dispersion12_energy_array(r_coord_array, sigma):
    ""
    return [h_ali(r, sigma) for r in r_coord_array]
    
def dispersion12_force_array(r_coord_array, sigma):
    ""
    return [dh_ali(r, sigma) for r in r_coord_array]


def cation_pi_dispersion6_energy_array(r_coord_array, sigma):
    ""
    return [g_catpi(r, sigma) for r in r_coord_array]


def cation_pi_dispersion6_force_array(r_coord_array, sigma):
    ""
    return [dg_catpi(r, sigma) for r in r_coord_array]


def cation_pi_dispersion12_energy_array(r_coord_array, sigma):
    ""
    return [h_catpi(r, sigma) for r in r_coord_array]


def cation_pi_dispersion12_force_array(r_coord_array, sigma):
    ""
    return [dh_catpi(r, sigma) for r in r_coord_array]

def ioncalc(c=150,T=300):
	'''
	Calculates the kappa factor in the Debye-Huckel term in the electrostatics.
	Assumes a standard value of 150mM ionic strength (i.e. 150mM monovalent salt) and T=300K
	'''

	e_0 = 8.85418781*10**-12							#Calculate kappa as a function of concentration and T
	k_b = 1.38064853*10**-23
	e   = 1.60217662*10**-19
	N_A = 6.02214076*10**23
	e_r = 78

	I   = c
	d   = ((e_0*e_r*k_b*T)/(2*N_A*(e**2)*I))**(0.5)
	k   = (d*10**9)**-1
	
	return k

def f(r,k):
    """Coloumbic potential energy function.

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
    if r>= 0.3:
        frac1 = (r**2)/(z**2)								#Calculate sigmoidal function
        frac2 = (np.exp(r/z)) / ((np.exp(r/z)-1)**2)
        e_r   = S_s*(1 - frac1*frac2)

        f     = (e_r*r)**(-1) * np.exp(-k*r)				#Calculate modified Coulomb potential
    else:
        f = 0.0
    return f

def df(flist):
    """numerical derivative of coloumbic energy.

    Parameters
    ----------
    flist : TYPE
        DESCRIPTION.

    Returns
    -------
    dz : TYPE
        DESCRIPTION.

    """
    dy    = np.diff(flist)/0.002						#Calculate derivative of f using numpy.
    dy    = np.ndarray.tolist(dy)
    
    dy.append(dy[len(dy)-1])
    if len(dy)>149:
        dy[149] = 0			#Repairs a mistake made by np.diff algorithm. Presumably about discontinuity

    dz = []
    for i in dy:
        dz.append(-i)

    return dz

# Functions for Cation pi 8-6

def h_catpi(r, sigma):
    ""
    if r< 0.3:
        return  (0.3*dh_catpi(r, sigma)+h_catpi(0.3,sigma))-dh_catpi(r, sigma)*r
    else:
        return 3*(sigma/r)**8

def dh_catpi(r, sigma):
    ""
    if r< 0.3:
        return dh_catpi(0.3, sigma)
    else:
        return 24*(sigma**8)/(r**9)

def g_catpi(r, sigma):
    ""
    if r< 0.3:
        return (0.3*dg_catpi(r, sigma)+g_catpi(0.3, sigma))-dg_catpi(r, sigma)*r 
    else:
        return -4 *(sigma/r)**6

def dg_catpi(r, sigma):
    ""
    if r< 0.3:
        return dg_catpi(0.3, sigma)
    else:
        return -24 * (sigma**6)/(r**7)

# FUNCTIONS FOR ALI-8-6

def g_ali(r,sigma):
	if r < 0.3:
		return (0.3*dg_ali(r, sigma)+g_ali(0.3,sigma))-dg_ali(r, sigma)*r 		#Linear function with slope of g(0.3)
	elif r < sigma:
		return -(4.0/3.0)*(sigma/r)**6 + (1.0/3.0)
	else:
		return -(sigma/r)**8

def dg_ali(r,sigma):
	if r < 0.3:
		return dg_ali(0.3, sigma)								# = Slope of g(0.3) = dg(0.3)
	elif r < sigma:
		return -(8*sigma**6)/(r**7)
	else:
		return -(8*sigma**8)/(r**9)

def h_ali(r,sigma):
	if r < 0.3:
		return (0.3*dh_ali(r, sigma)+h_ali(0.3, sigma))-dh_ali(r, sigma)*r 		#Linear function with slope of h(0.3)
	else:
		return (sigma/r)**8

def dh_ali(r,sigma):
	if r < 0.3:
		return (8*sigma**8)/(0.3**9)				# = Slope of h(0.3) = dh(0.3)
	else:
		return (8*sigma**8)/(r**9)