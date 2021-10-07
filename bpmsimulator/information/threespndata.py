# -*- coding: utf-8 -*-
"""
3SPN simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
from openmm import unit
import bpmsimulator.tablegenerators.threespnnonbondedtablegenerators as threespngen

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"


k_b = 0.6 * unit.kilojoule_per_mole / unit.angstrom**2 # kJ/mol/A2
k_theta = 200 * unit.kilojoule_per_mole / unit.radian**2  # kJ/mol/rad2
k_phi = 6.0 * unit.kilojoule_per_mole  # kJ/mol
epsilon_r = 1.0 * unit.kilojoule_per_mole  # kJ/mol


BOND_TYPE_MAP = {
    "P5S" : 50,
    "SP3" : 51,
    "SA" : 52,
    "ST" : 53,
    "SG" : 54,
    "SC" : 55,
    }

TORSION_TYPE_MAP = {
    "5PSPS3": 50,
    "5SPSP3": 51
    }

EQUILIBRIUM_BOND_LENGTHS = { #angstroms
    "P5S" : 3.899 * unit.angstrom,
    "SP3" : 3.559 * unit.angstrom,
    "SA" : 4.670 * unit.angstrom,
    "ST" : 4.189 * unit.angstrom,
    "SG" : 4.829 * unit.angstrom,
    "SC" : 3.844 * unit.angstrom
    }

EQUILIBRIUM_BOND_ANGLES = { # Degrees
    "SPS" : 94.49 * unit.degree,
    "PSP" : 120.15 * unit.degree,
    "PSA" : 103.53 * unit.degree,
    "PST" : 92.06 * unit.degree,
    "PSG" : 107.40 * unit.degree,
    "PSC"  : 103.79 * unit.degree,
    "ASP" : 112.07 * unit.degree,
    "TSP" : 116.68 * unit.degree,
    "GSP" : 110.12 * unit.degree,
    "CSP" : 110.33 * unit.degree,
    }


EQUILBRIUM_TORSION_ANGLES = { # degrees
    "5PSPS3": -154.79 * unit.degree,
    "5SPSP3": -179.17 * unit.degree,
    }

TORSION_SIGMA = 0.30 *unit.degree

BEAD_MASSES = { #Daltons
    "P": 94.97,
    "S": 83.11,
    "A":134.1,
    "T":125.1,
    "G":150.1, 
    "C":110.1,
    }

BEAD_DIAMETERS = { # Angstroms
    "P": 4.5,
    "S": 6.4,
    "A": 5.4,
    "T": 7.1,
    "G": 4.9,
    "C": 6.4,
    }

BEAD_CHARGES = { #elementary charge
    "P": -0.6,
    "S": 0.0,
    "A": 0.0,
    "T": 0.0,
    "G": 0.0,
    "C": 0.0,
    }

def create_nb_forcefieldtable():
    ""
    contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
"""
    # WRITE SAME-SAME ENERGIES
    
    interaction_list = []
    for bead in BEAD_MASSES.keys():
        mass = BEAD_MASSES[bead]
        charge = BEAD_CHARGES[bead]
        c6  = 0.0
        c12 = 0.0

        interaction = '{:s} \t {:s} \t {:f} \t {:f} \t {:s}  \t {:E}  \t {:E} '.format(bead, bead, mass, charge, 'A', c6, c12)
        interaction_list.append(interaction)
    
    contents += "\n".join(interaction_list)
    return contents +"\n\n"

def get_mdp_filenames():
    ""
    em_file = (RESOURCES_PATH / "3spn/EM_chain.mdp").absolute().as_posix()
    eq_file = (RESOURCES_PATH / "3spn/EQ_chain.mdp").absolute().as_posix()
    md_file = (RESOURCES_PATH / "3spn/MD_chain.mdp").absolute().as_posix()
    return {"EM": em_file,
            "EQ": eq_file,
            "MD": md_file}

def get_nonbonded_potential_filename(output_filename, ion_conc, temperature, sigma):
    ""
    threespngen.create_non_bonded_potential_file(output_filename, ion_conc, temperature, sigma)
    return output_filename

def get_bonded_potential_filenames():
    ""
    bond_potentials = [file.absolute().as_posix() for file in get_bond_potential_filenames()]
    torsion_potentials = [file.absolute().as_posix() for file in get_dihedral_potential_filenames()]
    return bond_potentials + torsion_potentials

def get_bond_potential_filenames():
    ""
    return RESOURCES_PATH.glob("3spntables/table_b*.xvg")

def get_dihedral_potential_filenames():
    ""
    return RESOURCES_PATH.glob("3spntables/table_d*.xvg")