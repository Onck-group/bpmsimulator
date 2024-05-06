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

EQUILIBRIUM_BOND_LENGTHS = {  # nm
    "PEG": 0.6 * unit.nanometer,
}

EQUILIBRIUM_BOND_ANGLES = {  # Degrees
    "PEG": 170 * unit.degree,
}

BEAD_CHARGES = {
    "PEG": 0.0,
}

