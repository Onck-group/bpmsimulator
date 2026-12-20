# -*- coding: utf-8 -*-
"""
Crowder simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import copy
from openmm import unit
from bpmsimulator.information import onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"

k_b = 10000 * unit.kilojoule_per_mole / unit.nanometer**2  # kJ/mol/nm2
k_theta = 1000 * unit.kilojoule_per_mole / unit.radian**2  # kJ/mol/rad2
BEAD_MASS = 88  # unit.dalton
BEAD_DIAMETER = 0.600  # unit.nanometer

CROWDER_BEAD_HYDROPHOBICITIES = {
    "PEG": 0.0
    }

STANDARD_V2_REPULSION = {
    "PEG": onebpadata.eps_rep_v2* 2**8
    }

EQUILIBRIUM_BOND_LENGTHS = {  # nm
    "PEG": 0.6 * unit.nanometer,
}

EQUILIBRIUM_BOND_ANGLES = {  # Degrees
    "PEG": 170 * unit.degree,
}

BEAD_CHARGES = {
    "PEG": 0.0,
}

def create_nb_forcefieldtable(
    atomtype_header=True,
    hydrophobicities=None,
    charges=None,
    repulsion=None,
    alpha=None,
    hydrophobic_strength=None,
):
    """"""
    if atomtype_header:
        contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
"""
    else:
        contents = ""
    # WRITE SAME-SAME ENERGIES
    A1 = [
        "PEG",
    ]
    interaction_list = []
    hp_values = copy.deepcopy(CROWDER_BEAD_HYDROPHOBICITIES)
    if hydrophobicities is not None:
        hp_values.update(hydrophobicities)
    charge_values = copy.deepcopy(BEAD_CHARGES)
    if charges is not None:
        charge_values.update(charges)
    repulsion_values = copy.deepcopy(STANDARD_V2_REPULSION)
    if repulsion is not None:
        repulsion_values.update(repulsion)
    if alpha is None:
        alpha = onebpadata.DEFAULT_ALPHA_V2_2

    if hydrophobic_strength is None:
        eps_HP = onebpadata.DEFAULT_eps_HP_v2
    else:
        eps_HP = hydrophobic_strength
    for i in [*A1, ]:
        c6 = onebpadata.eps_ij_calc(i, i, 1.0, hp_values, eps_HP, alpha)
        c12 = repulsion_values[i]

        interaction = "{:s} \t {:s} \t {:d} \t {:f} \t {:s}  \t {:E}  \t {:E}".format(
            i, i, BEAD_MASS, charge_values[i], "A", c6, c12
        )
        interaction_list.append(interaction)

    contents += "\n".join(interaction_list)
    if atomtype_header:
        return contents + "\n\n"
    else:
        return contents