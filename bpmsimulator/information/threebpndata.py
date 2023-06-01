# -*- coding: utf-8 -*-
"""
3BPN simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import copy
from openmm import unit
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.tablegenerators.threebpnnonbondedpotential as threebpnnonbondedpotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"

k_b = 10000 * unit.kilojoule_per_mole / unit.nanometer**2  # kJ/mol/nm2
k_theta = 1000 * unit.kilojoule_per_mole / unit.radian**2  # kJ/mol/rad2
BEAD_MASS = 100  # unit.dalton
BEAD_DIAMETER = 0.600  # unit.nanometer
BEAD_EPSILON = 0.1  # unit.kilojoule_per_mole

NA_1BPA_HYDROPHOBICITIES = {
    "NP": 0.07173,
    "NR": 0.75472,
    "NA": 0.28905,
    "NC": 0.32009,
    "NG": 0.04069,
    "NU": 0.38218,
    "NT": 0.38218,  # Set to the same as U though may need tuning in future.
    "NN": 0.44427,
    "Na": 0.19591, # sulfur group
    "Nl": 0.8789,  # 3 rings group
    "Ne": 0.47531, # central ring group
    "Nx": 0.78576, # maleimide group 
}


STANDARD_V1_NA_1BPA_REPULSIONS = {
    key: onebpadata.eps_rep_v1 for key in NA_1BPA_HYDROPHOBICITIES.keys()
}
# Set NT to the same as NU though may need tuning in future if we are to explore DNA.
STANDARD_V2_NA_1BPA_REPULSIONS = {
    key: onebpadata.eps_rep_v2 for key in NA_1BPA_HYDROPHOBICITIES.keys()
}


EQUILIBRIUM_BOND_LENGTHS = {  # nm
    "RA": 0.586 * unit.nanometer,
    "RC": 0.586 * unit.nanometer,
    "RG": 0.586 * unit.nanometer,
    "RT": 0.586 * unit.nanometer,
    "RU": 0.586 * unit.nanometer,
    "P5R": 0.390 * unit.nanometer,
    "RP3": 0.390 * unit.nanometer,
    "PP": 0.290 * unit.nanometer,
    "RN": 0.520 * unit.nanometer,
    "al": 0.380 * unit.nanometer,
    "le": 0.510 * unit.nanometer,
    "ex": 0.460 * unit.nanometer,
}

EQUILIBRIUM_BOND_ANGLES = {  # Degrees
    "RPR": 95.2 * unit.degree,
    "PRP": 113.1 * unit.degree,
    "ARP": 100.8 * unit.degree,  # 5' P-Ribose
    "PRA": 91.1 * unit.degree,  # 3' P-Ribose
    "CRP": 100.8 * unit.degree,  # 5' P-Ribose
    "PRC": 91.1 * unit.degree,  # 3' P-Ribose
    "GRP": 100.8 * unit.degree,  # 5' P-Ribose
    "PRG": 91.1 * unit.degree,  # 3' P-Ribose
    "TRP": 100.8 * unit.degree,  # 5' P-Ribose
    "PRT": 91.1 * unit.degree,  # 3' P-Ribose
    "URP": 100.8 * unit.degree,  # 5' P-Ribose
    "PRU": 91.1 * unit.degree,  # 3' P-Ribose
    "RPP": 116.2 * unit.degree,# 5' P-ribose
    "PPR": 116.2 * unit.degree,# 5' P-ribose
    "PRN": 79.8 * unit.degree, # Nicotinamide angle
    "ala": 69.2 * unit.degree, # S - 3Rings - S
    "ale": 143.0 * unit.degree, # S - 3Rings - CentralRing
    "lex": 142.5 * unit.degree, # 3Rings - CentralRing - Maleimide
}

BEAD_CHARGES = {  # elementary charge
    "NP": -1.0,
    "NR": 0.0,
    "NA": 0.0,
    "NT": 0.0,
    "NG": 0.0,
    "NC": 0.0,
    "NU": 0.0,
    "NN": 0.0,
    "Na": -1.0,
    "Nl": 0.0,
    "Ne": 0.0,
    "Nx": 0.0,
}


DEFAULT_CATION_PI_EPSILON_DICT = {  # kJ/mol
    "RNA": 2.5,
    "RNG": 2.5,
    "RNC": 2.5,
    "RNU": 2.5,
    "RNN": 2.5, # should be refined
    "KNA": 2.5,
    "KNG": 2.5,
    "KNC": 2.5,
    "KNU": 2.5,
    "KNN": 2.5, # should be refined
}

BEAD_MASSES = {
    "NP": BEAD_MASS,
    "NR": BEAD_MASS,
    "NA": BEAD_MASS,
    "NT": BEAD_MASS,
    "NG": BEAD_MASS,
    "NC": BEAD_MASS,
    "NU": BEAD_MASS,
    "NN": BEAD_MASS,
    "Na": BEAD_MASS,
    "Nl": BEAD_MASS,
    "Ne": BEAD_MASS,
    "Nx": BEAD_MASS,
}

BEAD_DIAMETERS = {
    "NP": BEAD_DIAMETER,
    "NR": BEAD_DIAMETER,
    "NA": BEAD_DIAMETER,
    "NT": BEAD_DIAMETER,
    "NG": BEAD_DIAMETER,
    "NC": BEAD_DIAMETER,
    "NU": BEAD_DIAMETER,
    "NN": BEAD_DIAMETER,
    "Na": BEAD_DIAMETER,
    "Nl": BEAD_DIAMETER,
    "Ne": BEAD_DIAMETER,
    "Nx": BEAD_DIAMETER,

}


V1_parameters = {
    "hydrophobicities": NA_1BPA_HYDROPHOBICITIES,
    "charges": BEAD_CHARGES,
    "repulsions": STANDARD_V1_NA_1BPA_REPULSIONS,
    "alpha": onebpadata.DEFAULT_ALPHA_V1,
    "hydrophobic_strength": onebpadata.DEFAULT_eps_HP_v1,
    "electrostatic_pairs": False,
    "electrostatic_interactions": None,
    "nonbonded_pairs": False,
    "nonbonded_interactions": None,
}

V2_parameters = {
    "hydrophobicities": NA_1BPA_HYDROPHOBICITIES,
    "charges": BEAD_CHARGES,
    "repulsions": STANDARD_V2_NA_1BPA_REPULSIONS,
    "alpha": onebpadata.DEFAULT_ALPHA_V2,
    "hydrophobic_strength": onebpadata.DEFAULT_eps_HP_v2,
    "electrostatic_pairs": True,
    "electrostatic_interactions": onebpadata.create_electrostatic_dict(
        [
            "NP",
        ],
        eps_value=onebpadata.DEFAULT_eps_HP_v2,
    ),
    "nonbonded_pairs": False,
    "nonbonded_interactions": None,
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


RESNAME_NUCLEOTIDE_MAP = {
    "G": "NG",
    "C": "NC",
    "U": "NU",
    "A": "NA",
    "2MG": "NG",  # N methyl
    "H2U": "NU",  # dihydro
    "M2G": "NG",  # Dimethyl-
    "OMC": "NC",  # O methyl
    "OMG": "NG",  # O methyl
    "PSU": "NU",  # Pseudo
    "5MC": "NC",  # Methyl
    "7MG": "NG",  # Methyl
    "5MU": "NU",  # Methyl
    "1MA": "NA",  # Methyl
    "1MG": "NG",  # Methyl
}


def create_nb_forcefieldtable(
    atomtype_header=True,
    onebpa=False,
    hydrophobicities=None,
    charges=None,
    repulsion=None,
    alpha=None,
    hydrophobic_strength=None,
    electrostatic_pairs=False,
    electrostatic_interactions=None,
):
    """"""
    if atomtype_header:
        contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
"""
    else:
        contents = ""
    # WRITE SAME-SAME ENERGIES

    interaction_list = []
    hp_values = copy.deepcopy(NA_1BPA_HYDROPHOBICITIES)
    if hydrophobicities is not None:
        hp_values.update(hydrophobicities)
    charge_values = copy.deepcopy(BEAD_CHARGES)
    if charges is not None:
        charge_values.update(charges)
    repulsion_values = copy.deepcopy(STANDARD_V2_NA_1BPA_REPULSIONS)
    if repulsion is not None:
        repulsion_values.update(repulsion)
    if alpha is None:
        alpha = onebpadata.DEFAULT_ALPHA_V2

    if hydrophobic_strength is None:
        eps_HP = onebpadata.DEFAULT_eps_HP_v2
    else:
        eps_HP = hydrophobic_strength
    for bead in BEAD_MASSES.keys():
        mass = BEAD_MASSES[bead]
        charge = charge_values[bead]
        if onebpa:
            c6 = eps_HP * ((hp_values[bead] * hp_values[bead]) ** alpha) ** 0.5
            c12 = repulsion_values[bead]
        else:
            c6 = 4 * BEAD_EPSILON * BEAD_DIAMETER**6
            c12 = 4 * BEAD_EPSILON * BEAD_DIAMETER**12
        bead_name = bead

        interaction = "{:s} \t {:s} \t {:f} \t {:f} \t {:s}  \t {:E}  \t {:E} ".format(
            bead_name, bead_name, mass, charge, "A", c6, c12
        )
        interaction_list.append(interaction)

    contents += "\n".join(interaction_list)
    if atomtype_header:
        if electrostatic_pairs:
            contents += "\n\n"
            contents += (
                onebpadata.create_electrostatic_nonbonded_forcefield_table(
                    nb_header=True,
                    electrostatic_interactions=electrostatic_interactions,
                )
                + "\n"
            )
        return contents + "\n\n"
    else:
        return contents


def create_cat_pi_nonbonded_forcefield_table(nb_header=True, catpi_interations=None):
    """"""
    if nb_header:
        contents = """
[ nonbond_params ]
; i    j    func   C    A

"""
    else:
        contents = ""
    bead_cation = ["R", "K"]
    bead_aromatic = ["NA", "NG", "NC", "NU", "NN"]
    interaction_list = []
    catpi_values = copy.deepcopy(DEFAULT_CATION_PI_EPSILON_DICT)
    if catpi_interations is not None:
        catpi_values.update(catpi_interations)
    for bead_i in bead_cation:
        for bead_j in bead_aromatic:
            interaction = "{:s} \t {:s} \t {:d} \t {:E} \t {:E} ".format(
                bead_i,
                bead_j,
                1,
                catpi_values[bead_i + bead_j],
                catpi_values[bead_i + bead_j],
            )
            interaction_list.append(interaction)
    contents += "\n".join(interaction_list)
    return contents


def get_nonbonded_potential_filename(
    output_filename, ion_conc, temperature, sigma, sigmoidal=False, onebpa=False
):
    """"""
    threebpnnonbondedpotential.create_non_bonded_potential_file(
        output_filename,
        ion_conc,
        temperature,
        sigma,
        sigmoidal=sigmoidal,
        onebpa=onebpa,
    )
    return output_filename
