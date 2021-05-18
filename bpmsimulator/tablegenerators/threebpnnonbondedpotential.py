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


def r_coords():
    ""
    return np.arange(0, 3001*0.002, 0.002)

def coulomb_energy_array(ion_conc, temperature, r_coord_array):
    ""
    kappa = coulombcalc.kappa_calc(ion_conc, temperature)
    return [coulombcalc.coulombic_debye_huckel_potential(r, kappa) for r in r_coord_array]
    
def coulomb_force_array(ion_conc, temperature, r_coord_array):
    ""
    return coulombcalc.coulombic_numerical_potential_force(coulomb_energy_array(ion_conc, temperature, r_coord_array))

def dispersion6_energy_array(r_coord_array, sigma):
    ""
    return [0.0 for r in r_coord_array]

def dispersion6_force_array(r_coord_array, sigma):
    ""
    return [0.0 for r in r_coord_array]
    
def dispersion12_energy_array(r_coord_array, sigma):
    ""
    return [0.0 for r in r_coord_array]
    
def dispersion12_force_array(r_coord_array, sigma):
    ""
    return [0.0 for r in r_coord_array]




