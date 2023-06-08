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
BEAD_MASS = 100

PTM_BEAD_HYDROPHOBICITIES = {
    "DS": 0.19591, # sulfur group
    "DF": 0.8789,  # 3 rings group- Fluorophore
    "DA": 0.47531, # central ring group- amide
    "DM": 0.78576, # maleimide group 
}

EQUILIBRIUM_BOND_LENGTHS = {  # nm
    "SF": 0.380 * unit.nanometer,
    "FA": 0.510 * unit.nanometer,
    "AM": 0.460 * unit.nanometer,
}

EQUILIBRIUM_BOND_ANGLES = {  # Degrees
    "SFS": 69.2 * unit.degree, # S - 3Rings - S
    "SFA": 143.0 * unit.degree, # S - 3Rings - CentralRing
    "FAM": 142.5 * unit.degree, # 3Rings - CentralRing - Maleimide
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