# -*- coding: utf-8 -*-
"""
Create tabulated non bonded potentials for the 1BPA method, based on ion strength.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import numpy as np
import bpmsimulator.tablegenerators.nonbondedpotentialcalculator as nonbondcalc
import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_non_bonded_potential_file(filename, ion_conc, temperature, sigma,sigmoidal=False, onebpa=False):
    ""
    potential_file_contents = generate_potentials(ion_conc, temperature, sigma, sigmoidal=sigmoidal,
                                                  onebpa=onebpa)
    with open(filename, "w") as out_file:
        out_file.write(potential_file_contents)


def generate_potentials(ion_conc, temperature, sigma, sigmoidal=False, onebpa=False):
    ""
    r_coords_array = nonbondcalc.r_coords()
    coulomb_energy = coulombcalc.coulomb_energy_array(ion_conc, temperature, r_coords_array,sigmoidal=sigmoidal)
    coulomb_force = coulombcalc.coulomb_force_array(ion_conc, temperature, r_coords_array, sigmoidal=sigmoidal)
    
    disp6_energy  = dispersion6_energy_array(r_coords_array, sigma, onebpa=onebpa)
    disp6_force = dispersion6_force_array(r_coords_array, sigma, onebpa=onebpa)
    disp12_energy = dispersion12_energy_array(r_coords_array, sigma, onebpa=onebpa)
    disp12_force = dispersion12_force_array(r_coords_array, sigma, onebpa=onebpa)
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




def dispersion6_energy_array(r_coord_array, sigma, onebpa=False):
    ""
    if onebpa:
        return [nonbondcalc.g_ali(r, sigma) for r in r_coord_array]
    else:
        return [0.0 for r in r_coord_array]

def dispersion6_force_array(r_coord_array, sigma, onebpa=False):
    ""
    if onebpa:
        return [nonbondcalc.dg_ali(r, sigma) for r in r_coord_array]
    else:
        return [0.0 for r in r_coord_array]
    
def dispersion12_energy_array(r_coord_array, sigma, onebpa=False):
    ""
    if onebpa:
        return [nonbondcalc.h_ali(r, sigma) for r in r_coord_array]
    else:
        return [0.0 for r in r_coord_array]
    
def dispersion12_force_array(r_coord_array, sigma, onebpa=False):
    ""
    if onebpa:
        return [nonbondcalc.dh_ali(r, sigma) for r in r_coord_array]
    else:
        return [0.0 for r in r_coord_array]




