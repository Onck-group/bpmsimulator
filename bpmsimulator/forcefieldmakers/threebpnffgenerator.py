# -*- coding: utf-8 -*-
"""
3SPN OpenMM forcefield maker.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import pandas
import math
import numpy as np
import simtk.openmm.app as app
import simtk.openmm as mm
from simtk import unit
import bpmsimulator.information.aainformation as bpminf
import bpmsimulator.information.threebpndata as threebpndata
logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)

RESOURCES_PATH = pathlib.Path(__file__).parents[0] / "resources"


def update_openmm_element_definitions():
    ""
    
    for i, letter_code in enumerate(sorted(threebpndata.BEAD_MASSES.keys())):
        element_name =  element_name_from_lettercode(letter_code)
        element_symbol = element_symbol_from_lettercode(letter_code)
        element_number = 1150 + i
        LOGGER.debug("New element: %s , %s , %d", element_name, element_symbol, element_number)
        try:
            app.Element(element_number, element_name, element_symbol, threebpndata.BEAD_MASSES[letter_code] * unit.dalton)
        except ValueError as val_err:
            if "Duplicate" in val_err.args[0]:
                LOGGER.warn("Attempted to overwirte element definition.")
                continue
            else:
                raise val_err
    LOGGER.info("updated Element definitions")
    
def element_name_from_lettercode(na_letter_name):
    ""
    return "{}-3BPN".format(na_letter_name)

def element_symbol_from_lettercode(na_letter_name):
    ""
    return "N{}1".format(na_letter_name)



def create_bonded_potential():
    ""
    potential = mm.HarmonicBondForce()
    potential.setForceGroup(1)
    return potential

def create_angle_potential():
    ""
    potential = mm.HarmonicAngleForce()
    potential.setForceGroup(2)
    return potential