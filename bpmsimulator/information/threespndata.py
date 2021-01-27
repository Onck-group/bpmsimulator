# -*- coding: utf-8 -*-
"""
3SPN simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"


k_b = 0.6 # kJ/mol/2
k_theta = 200 # kJ/mol/rad2
k_phi = 6.0 # kJ/mol
epsilon_r = 1.0 # kJ/mol


EQUILIBRIUM_BOND_LENGTHS = { #angstroms
    "P5S" : 3.899,
    "SP3" : 3.559,
    "SA" : 4.670,
    "ST" : 4.189,
    "SG" : 4.829,
    "SC" : 3.844
    }

EQUILIBRIUM_BOND_ANGLES = { # Degrees
    "SPS" : 94.49,
    "PSP" : 120.15,
    "PSA" : 103.53,
    "PST" : 92.06,
    "PSG" : 107.40,
    "PSC"  : 103.79,
    "ASP" : 112.07,
    "TSP" : 116.68,
    "GSP" : 110.12,
    "CSP" : 110.33,
    }


EQUILBRIUM_TORSION_ANGLES = { # degrees
    "5PSPS3": -154.79,
    "5SPSP3": -179.17,
    }

TORSION_SIGMA = 0.30