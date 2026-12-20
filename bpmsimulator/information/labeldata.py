# -*- coding: utf-8 -*-
"""
Post translational modification BPM simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import copy
from openmm import unit
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"

k_b = 10000 * unit.kilojoule_per_mole / unit.nanometer**2  # kJ/mol/nm2
k_theta = 1000 * unit.kilojoule_per_mole / unit.radian**2  # kJ/mol/rad2
BEAD_DIAMETER = 0.600  # unit.nanometer
BEAD_MASS = 100

PTM_BEAD_HYDROPHOBICITIES = {
    "DS": 0.19591, # sulfur group
    "DF": 0.8789,  # 3 rings group- Fluorophore
    "DA": 0.47531, # central ring group- amide
    "DM": 0.78576, # maleimide group 
}

PTM_BEAD_REPULSIONS = {
    key: onebpadata.eps_rep_v2 for key in PTM_BEAD_HYDROPHOBICITIES.keys()
}

EQUILIBRIUM_BOND_LENGTHS = {  # nm
    "SF": 0.380 * unit.nanometer,
    "SS": 0.440 * unit.nanometer,
    "FA": 0.510 * unit.nanometer,
    "AM": 0.460 * unit.nanometer,
    "PROTEIN": 0.500 * unit.nanometer, #placeholder for label bond distance to amino acid.
}

EQUILIBRIUM_BOND_ANGLES = {  # Degrees
    "SFS": 69.2 * unit.degree, # S - 3Rings - S
    "SFA": 143.0 * unit.degree, # S - 3Rings - CentralRing
    "FAM": 142.5 * unit.degree, # 3Rings - CentralRing - Maleimide
    "PROTEIN": 90.0 * unit.degree, #placeholder for label bond distance to amino acid.
}

BEAD_CHARGES = {  # elementary charge
    "DS": -1.0,
    "DF": 0.0,
    "DA": 0.0,
    "DM": 0.0,
}

BEAD_MASSES = {
    "DS": BEAD_MASS,
    "DF": BEAD_MASS,
    "DA": BEAD_MASS,
    "DM": BEAD_MASS,
}

BEAD_DIAMETERS = {
    "DS": BEAD_DIAMETER,
    "DF": BEAD_DIAMETER,
    "DA": BEAD_DIAMETER,
    "DM": BEAD_DIAMETER,

}

LABEL_ELECTROSTATIC_EPSILON_DICT = onebpadata.create_electrostatic_dict(
    beads=["DS"],
    eps_value=onebpadata.eps_rep_v1 / 2.0
)

LABEL_PARAMETERS = {
    "hydrophobicities": PTM_BEAD_HYDROPHOBICITIES,
    "charges": BEAD_CHARGES,
    "repulsions": PTM_BEAD_REPULSIONS,
    # "alpha": onebpDEFAULT_ALPHA_V2,
    # "hydrophobic_strength": DEFAULT_eps_HP_v2,
    # "electrostatic_pairs": True,
    # "electrostatic_interactions": LABEL_ELECTROSTATIC_EPSILON_DICT,
    # "nonbonded_pairs": True,
    # "nonbonded_interactions": create_nonbonded_pairs_dict(eps_value=eps_rep_v2),
    # "catpi": DEFAULT_CATION_PI_EPSILON_DICT_V2,
    # "nucleotide_catpi": False,
    # "r_catpi": r_catpi_v2,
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
    hp_values = copy.deepcopy(PTM_BEAD_HYDROPHOBICITIES)
    if hydrophobicities is not None:
        hp_values.update(hydrophobicities)
    charge_values = copy.deepcopy(BEAD_CHARGES)
    if charges is not None:
        charge_values.update(charges)
    repulsion_values = copy.deepcopy(PTM_BEAD_REPULSIONS)
    if repulsion is not None:
        repulsion_values.update(repulsion)
    if alpha is None:
        alpha = onebpadata.DEFAULT_ALPHA_V2_2

    if hydrophobic_strength is None:
        eps_HP = onebpadata.DEFAULT_eps_HP_v2
    else:
        eps_HP = hydrophobic_strength
    for bead in BEAD_MASSES.keys():
        mass = BEAD_MASSES[bead]
        charge = charge_values[bead]
        c6 = eps_HP * ((hp_values[bead] * hp_values[bead]) ** alpha) ** 0.5
        c12 = repulsion_values[bead]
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
                    electrostatic_bead_names=["DS"]
                )
                + "\n"
            )
        return contents + "\n\n"
    else:
        return contents