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
import openmm.app as app
import openmm as mm
from openmm import unit
import bpmsimulator.information.aainformation as bpminf
import bpmsimulator.information.threespndata as threespndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)

RESOURCES_PATH = pathlib.Path(__file__).parents[0] / "resources"


def update_openmm_element_definitions():
    """"""

    for i, letter_code in enumerate(sorted(threespndata.BEAD_MASSES.keys())):
        element_name = element_name_from_lettercode(letter_code)
        element_symbol = element_symbol_from_lettercode(letter_code)
        element_number = 1100 + i
        LOGGER.debug(
            "New element: %s , %s , %d", element_name, element_symbol, element_number
        )
        try:
            app.Element(
                element_number,
                element_name,
                element_symbol,
                threespndata.BEAD_MASSES[letter_code] * unit.dalton,
            )
        except ValueError as val_err:
            if "Duplicate" in val_err.args[0]:
                LOGGER.warn("Attempted to overwirte element definition.")
                continue
            else:
                raise val_err
    LOGGER.info("updated Element definitions")


def element_name_from_lettercode(na_letter_name):
    """"""
    return "{}-3SPN".format(na_letter_name)


def element_symbol_from_lettercode(na_letter_name):
    """"""
    return "{}N1".format(na_letter_name)


def bonded_potential_form():
    """"""
    return """k_b * (r - r0)^2 + 100 * k_b * (r- r0)^4"""


def create_bonded_potential():
    """"""
    potential = mm.CustomBondForce(bonded_potential_form())
    potential.addGlobalParameter(
        "k_b",
        threespndata.k_b.value_in_unit(unit.kilojoule_per_mole / unit.nanometer**2),
    )
    potential.addPerBondParameter("r0")
    potential.setForceGroup(1)
    return potential


def create_angle_potential():
    """"""
    potential = mm.HarmonicAngleForce()
    potential.setForceGroup(2)
    return potential


def torsion_potential_form():
    """"""
    return """-k_phi * exp(- (theta- phi_0)^2/(2 * sigma^2))"""


def create_torsion_potential():
    """"""
    potential = mm.CustomTorsionForce(torsion_potential_form())
    potential.addPerTorsionParameter("phi_0")
    potential.addGlobalParameter("k_phi", threespndata.k_phi)
    potential.addGlobalParameter(
        "sigma", threespndata.TORSION_SIGMA.value_in_unit(unit.radian)
    )
    potential.setForceGroup(3)
    return potential
