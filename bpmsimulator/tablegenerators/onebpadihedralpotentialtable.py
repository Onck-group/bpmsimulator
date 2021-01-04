# -*- coding: utf-8 -*-
"""
Create tabulated non bonded potentials for the 1BPA method, based on ion strength.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import math
import numpy as np
import bpmsimulator.forcefieldmakers.onebpaffgenerator as onebpaffgenerator

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def calculate_potential_all_theta(theta_array, parameters):
    ""
    potential_array = []
    for theta in theta_array:
        potential_array.append(calculate_dihedral_potential(theta, **parameters))
    return np.array(potential_array)

def dihedral_parameters():
    ""
    return onebpaffgenerator.dihedral_potential_parameters()

def calculate_dihedral_potential(theta_in_degrees, a1=0.0,
                                 a2=0.0,
                                 a3=0.0,
                                 a4=0.0,
                                 a5=0.0,
                                 a6=0.0,
                                 a7=0.0,
                                 a8=0.0,
                                 a9=0.0,
                                 a10=0.0,
                                 a11=0.0,
                                 a12=0.0,
                                 a13=0.0,):
    theta = theta_in_degrees * (math.pi /180.0)
    sin = np.sin
    cos = np.cos
    
    return a1 * sin(theta) + a2 * cos(theta) + a3 * sin(2* theta) + a4 * cos(2*theta) + a5 * sin(3 * theta) + a6 * cos(3 * theta) + a7 * sin(4 * theta) + a8 * cos(4 * theta) + a9 * sin(5 * theta) + a10 * cos(5 * theta) + a11 * sin(6 * theta) + a12 * cos(6 * theta) + a13