# -*- coding: utf-8 -*-
"""
Create tabulated bonded potentials for the 3SPN coarse grain description.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import numpy as np
import math
from openmm import unit
import bpmsimulator.information.threespndata as threespndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

def main():
    """Run generation of all required bonded and torsion tables.
    
    Called when script is run. Outputs tables to the resources/3spntables
    directory of this repository for reference.

    Returns
    -------
    None.

    """
    filename_stem = threespndata.RESOURCES_PATH
    for bond_type in threespndata.EQUILIBRIUM_BOND_LENGTHS.keys():
        create_bonded_potential_from_type(filename_stem, bond_type)
    
    for torsion_type in threespndata.EQUILBRIUM_TORSION_ANGLES.keys():
        create_torsion_potentialfrom_type(filename_stem, torsion_type)

def create_bonded_potential_from_type(filename_stem, bond_type):
    ""
    out_filename = create_output_filename(filename_stem, bond_type)
    k_b = threespndata.k_b.value_in_unit(unit.kilojoule_per_mole / unit.nanometer**2 )
    r_0 = threespndata.EQUILIBRIUM_BOND_LENGTHS[bond_type].value_in_unit(unit.nanometer)
    create_bonded_potential_table(out_filename, r_0, k_b)
    return out_filename
    
def create_torsion_potentialfrom_type(filename_stem, bond_type):
    ""
    out_filename = create_output_filename(filename_stem, bond_type, potential_type="torsion")
    k_phi = threespndata.k_phi.value_in_unit(unit.kilojoule_per_mole)
    phi_0 = threespndata.EQUILBRIUM_TORSION_ANGLES[bond_type].value_in_unit(unit.degree)
    sigma = threespndata.TORSION_SIGMA.value_in_unit(unit.degree)
    create_torsion_potential_table(out_filename, k_phi, phi_0, sigma)
    return out_filename

def create_output_filename(filename_stem, bond_type, potential_type="bond"):
    ""
    potential_initial = "b" if potential_type=="bond" else "d" if potential_type=="torsion" else "a"
    table_index = 5
    if potential_type =="bond":
        table_index = threespndata.BOND_TYPE_MAP[bond_type]
    elif potential_type == "torsion":
        table_index = threespndata.TORSION_TYPE_MAP[bond_type]
    filename = "table_{}{}.xvg".format(potential_initial, table_index)
    file_path = (pathlib.Path(filename_stem) / filename).absolute().as_posix()
    return file_path
    

def create_bonded_potential_table(filename, r_0, k_b):
    ""
    potential_file_contents = generate_bond_potentials(r_0, k_b)
    with open(filename, "w") as out_file:
        out_file.write(potential_file_contents)


def create_torsion_potential_table(filename, k_phi, phi_0, sigma):
    ""
    potential_file_contents = generate_torsion_potentials(k_phi, phi_0, sigma)
    with open(filename, "w") as out_file:
        out_file.write(potential_file_contents)

def generate_bond_potentials(r_0, k_b):
    ""
    r_array = generate_r_array()
    bond_energy_array = generate_bonded_potential_array(r_0, k_b)
    bond_force_array  = generate_neg_bonded_force_array(r_0, k_b)
    file_lines = []
    for i, r_value in enumerate(r_array):
        line_contents = "{:E}  {:E}  {:E}".format(r_value,
                                                  bond_energy_array[i],
                                                  bond_force_array[i])
        file_lines.append(line_contents)
    return "\n".join(file_lines) +"\n"

def generate_torsion_potentials(k_phi, phi_0, sigma):
    ""
    phi_array = generate_phi_array()
    torsion_energy_array  = generate_torsion_potential_array(k_phi, phi_0, sigma)
    torsion_force_array = generate_neg_torsion_force_array(k_phi, phi_0, sigma)
    file_lines = []
    for i, phi_value in enumerate(phi_array):
        line_contents = "{:E}  {:E}  {:E}".format(phi_value,
                                                  torsion_energy_array[i],
                                                  torsion_force_array[i])
        file_lines.append(line_contents)
    return "\n".join(file_lines) +"\n"
    



def generate_bonded_potential_array(r_0, k_b):
    ""
    r_array = generate_r_array()
    return [calculate_bond_potential(r, r_0, k_b) for r in r_array]

def generate_neg_bonded_force_array(r_0, k_b):
    ""
    r_array = generate_r_array()
    return [calculate_neg_bond_force(r, r_0, k_b) for r in r_array]


def generate_torsion_potential_array(k_phi, phi_0, sigma):
    ""
    phi_array = generate_phi_array()
    return [calculate_torsion_potential(phi, k_phi, phi_0, sigma) for phi in phi_array]

def generate_neg_torsion_force_array(k_phi, phi_0, sigma):
    ""
    phi_array = generate_phi_array()
    return [calculate_neg_torsion_force(phi, k_phi, phi_0, sigma) for phi in phi_array]

def generate_r_array():
    ""
    return np.arange(0.0, 50001*0.0002, 0.0002)

def generate_phi_array():
    ""
    return np.arange(-180.0, 180.01, 0.01 )


def calculate_neg_bond_force(r, r_0, k_b):
    ""
    return -2*k_b * (r- r_0) - 400 * k_b * (r- r_0)**3


def calculate_bond_potential(r, r_0, k_b):
    ""
    return k_b *(r- r_0)**2 + 100* k_b * (r- r_0)**4
    

def calculate_neg_torsion_force(phi, k_phi, phi_0, sigma):
    ""
    return - k_phi * ((phi- phi_0)/(sigma**2)) * np.exp(- (phi- phi_0)**2/(2 * sigma**2))
    
def calculate_torsion_potential(phi, k_phi, phi_0, sigma):
    ""
    return - k_phi * np.exp(- (phi- phi_0)**2/(2 * sigma**2))


if __name__ == '__main__':
    main()