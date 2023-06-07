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
import bpmsimulator.tablegenerators.threebpnnonbondedpotential as threebpnnonbondedpotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"

k_b = 10000 * unit.kilojoule_per_mole / unit.nanometer**2  # kJ/mol/nm2
k_theta = 1000 * unit.kilojoule_per_mole / unit.radian**2  # kJ/mol/rad2
BEAD_DIAMETER = 0.600  # unit.nanometer

PTM_BEAD_HYDROPHOBICITIES = {
    "Da": 0.19591, # sulfur group
    "DNl": 0.8789,  # 3 rings group
    "DNe": 0.47531, # central ring group
    "DNx": 0.78576, # maleimide group 
}

EQUILIBRIUM_BOND_LENGTHS = {  # nm
    "al": 0.380 * unit.nanometer,
    "le": 0.510 * unit.nanometer,
    "ex": 0.460 * unit.nanometer,
}

EQUILIBRIUM_BOND_ANGLES = {  # Degrees
    "ala": 69.2 * unit.degree, # S - 3Rings - S
    "ale": 143.0 * unit.degree, # S - 3Rings - CentralRing
    "lex": 142.5 * unit.degree, # 3Rings - CentralRing - Maleimide
}

BEAD_CHARGES = {  # elementary charge
    "Na": -1.0,
    "Nl": 0.0,
    "Ne": 0.0,
    "Nx": 0.0,
}

BEAD_MASSES = {
    "Na": BEAD_MASS,
    "Nl": BEAD_MASS,
    "Ne": BEAD_MASS,
    "Nx": BEAD_MASS,
}

BEAD_DIAMETERS = {
    "Na": BEAD_DIAMETER,
    "Nl": BEAD_DIAMETER,
    "Ne": BEAD_DIAMETER,
    "Nx": BEAD_DIAMETER,

}