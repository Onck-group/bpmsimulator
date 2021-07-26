# -*- coding: utf-8 -*-
"""
Concentration util methods.

The calculation of concentration or required box vectors for specific target 
concentrations. 

:Authors:
    Mark Driver <mdd31>
"""


import logging
import math
import numpy as np
from simtk.openmm.vec3 import Vec3
from simtk import unit
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.simulation.periodboundary import PeriodicBoundary


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def calculate_required_periodic_boundary(volume_in_nm):
    ""
    box_length = volume_in_nm **(1./3.)
    return PeriodicBoundary.from_specified_distance(box_length, unit=unit.nanometer)
    
def calculate_required_volume(target_concentration, number_of_species):
    ""
    volume = number_of_species / target_concentration
    
    return volume.in_units_of(unit.nanometer**3/unit.mole)


