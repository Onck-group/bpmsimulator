# -*- coding: utf-8 -*-
"""
Create tabulated non bonded potentials for the 1BPA method, based on ion strength.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import numpy as np
import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc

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
    kappa = coulombcalc.kappa_calc(ion_conc, temperature)
    return [coulombcalc.coulombic_debye_huckel_sigmoidal_potential(r, kappa) for r in r_coord_array]
    
def coulomb_force_array(ion_conc, temperature, r_coord_array):
    ""
    return coulombcalc.coulombic_numerical_potential_force(coulomb_energy_array(ion_conc, temperature, r_coord_array))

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