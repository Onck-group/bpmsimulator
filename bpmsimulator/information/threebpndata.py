# -*- coding: utf-8 -*-
"""
3BPN simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
from openmm import unit
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.tablegenerators.threebpnnonbondedpotential as threebpnnonbondedpotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"

k_b = 10000 * unit.kilojoule_per_mole / unit.nanometer**2 # kJ/mol/nm2
k_theta = 1000 * unit.kilojoule_per_mole / unit.radian**2  # kJ/mol/rad2
BEAD_MASS = 100  # unit.dalton
BEAD_DIAMETER = 0.600 # unit.nanometer
BEAD_EPSILON = 0.1 # unit.kilojoule_per_mole

NA_1BPA_HYDROPHOBICITIES = {"P": 0.07173,
                            "R": 0.75472,
                            "A": 0.28905,
                            "C": 0.32009,
                            "G": 0.04069,
                            "U": 0.38218,
                            "T": 0.38218, # SEt to the same as U though may need tuning in future.
}


EQUILIBRIUM_BOND_LENGTHS = { #nm
    "RA" : 0.586 * unit.nanometer,
    "RC" : 0.586 * unit.nanometer,
    "RG" : 0.586 * unit.nanometer,
    "RT" : 0.586 * unit.nanometer,
    "RU" : 0.586 * unit.nanometer,
    "P5R" : 0.390 * unit.nanometer,
    "RP3" : 0.390* unit.nanometer,
    }

EQUILIBRIUM_BOND_ANGLES = { # Degrees
    "RPR" : 95.2 * unit.degree,
    "PRP" : 113.1 * unit.degree,
    "ARP" : 100.8 * unit.degree, #5' P-Ribose
    "PRA" : 91.1 * unit.degree, #3' P-Ribose
    "CRP" : 100.8 * unit.degree, #5' P-Ribose
    "PRC" : 91.1 * unit.degree, #3' P-Ribose
    "GRP" : 100.8 * unit.degree, #5' P-Ribose
    "PRG" : 91.1 * unit.degree, #3' P-Ribose
    "TRP" : 100.8 * unit.degree, #5' P-Ribose
    "PRT" : 91.1 * unit.degree, #3' P-Ribose
    "URP" : 100.8 * unit.degree, #5' P-Ribose
    "PRU" : 91.1 * unit.degree, #3' P-Ribose
    }

BEAD_CHARGES = { #elementary charge
    "P": -1.0,
    "R": 0.0,
    "A": 0.0,
    "T": 0.0,
    "G": 0.0,
    "C": 0.0,
    "U": 0.0,
    }

BEAD_MASSES = {
    "P": BEAD_MASS,
    "R": BEAD_MASS,
    "A": BEAD_MASS,
    "T": BEAD_MASS,
    "G": BEAD_MASS,
    "C": BEAD_MASS,
    "U": BEAD_MASS,
    }

BEAD_DIAMETERS = {
    "P": BEAD_DIAMETER,
    "R": BEAD_DIAMETER,
    "A": BEAD_DIAMETER,
    "T": BEAD_DIAMETER,
    "G": BEAD_DIAMETER,
    "C": BEAD_DIAMETER,
    "U": BEAD_DIAMETER,
    }


DNA_PAIR_SIGMAS = {
    "BBs": 0.360 * unit.nanometer,
    
    "BB": BEAD_DIAMETER * unit.nanometer,
    "PP": BEAD_DIAMETER * unit.nanometer,
    "RR": BEAD_DIAMETER * unit.nanometer,
    "BR": BEAD_DIAMETER * unit.nanometer,
    "BP": BEAD_DIAMETER * unit.nanometer,
    "RP": BEAD_DIAMETER * unit.nanometer,
        
    }

DNA_PAIR_EPSILONS = {
    "BBs": 8.786 * unit.kilojoule_per_mole,
    "BB": BEAD_EPSILON * unit.kilojoule_per_mole,
    "PP": BEAD_EPSILON * unit.kilojoule_per_mole,
    "RR": BEAD_EPSILON * unit.kilojoule_per_mole,
    "BR": BEAD_EPSILON * unit.kilojoule_per_mole,
    "BP": BEAD_EPSILON * unit.kilojoule_per_mole,
    "RP": BEAD_EPSILON * unit.kilojoule_per_mole,
    }


def create_nb_forcefieldtable(atomtype_header=True, onebpa=False):
    ""
    if atomtype_header:
        contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
"""
    else:
        contents = ""
    # WRITE SAME-SAME ENERGIES
    
    interaction_list = []
    for bead in BEAD_MASSES.keys():
        mass = BEAD_MASSES[bead]
        charge = BEAD_CHARGES[bead]
        if onebpa:
            c6  = onebpadata.eps_HP * ( (NA_1BPA_HYDROPHOBICITIES[bead]*NA_1BPA_HYDROPHOBICITIES[bead])**onebpadata.alpha )**0.5
            c12 = onebpadata.eps_rep
        else:
            c6  = 4* BEAD_EPSILON * BEAD_DIAMETER**6
            c12 = 4* BEAD_EPSILON * BEAD_DIAMETER**12
        bead_name = "N" + bead

        interaction = '{:s} \t {:s} \t {:f} \t {:f} \t {:s}  \t {:E}  \t {:E} '.format(bead_name, bead_name, mass, charge, 'A', c6, c12)
        interaction_list.append(interaction)
    
    contents += "\n".join(interaction_list)
    if atomtype_header:
        return contents +"\n\n"
    else:
        return contents


def get_nonbonded_potential_filename(output_filename, ion_conc, temperature, 
                                     sigma, sigmoidal=False, onebpa=False):
    ""
    threebpnnonbondedpotential.create_non_bonded_potential_file(output_filename, ion_conc, temperature, sigma, sigmoidal=sigmoidal, onebpa=onebpa)
    return output_filename

def get_mdp_filenames():
    """Get default MDP files for single moelcule 3BPN calculations.

    Returns
    -------
    dict
        DESCRIPTION.

    """
    
    em_file = (RESOURCES_PATH / "3bpn/EM_chain.mdp").absolute().as_posix()
    eq_file = (RESOURCES_PATH / "3bpn/EQ_chain.mdp").absolute().as_posix()
    md_file = (RESOURCES_PATH / "3bpn/MD_chain.mdp").absolute().as_posix()
    return {"EM": em_file,
            "EQ": eq_file,
            "MD": md_file}
