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


def get_required_periodic_boundary(target_concentration, number_of_species):
    ""
    required_volume = calculate_required_volume(target_concentration, number_of_species)
    return calculate_required_periodic_boundary(required_volume/ unit.nanometer **3)
    

def calculate_required_periodic_boundary(volume_in_nm):
    ""
    box_length = volume_in_nm **(1./3.)
    return PeriodicBoundary.from_specified_distance(box_length, unit=unit.nanometer)
    
def calculate_required_volume(target_concentration, number_of_species):
    ""
    molar_volume = number_of_species / target_concentration
    
    molar_volume = molar_volume.in_unit_system(unit.md_unit_system)
    
    required_volume = molar_volume / unit.AVOGADRO_CONSTANT_NA
    return required_volume 


