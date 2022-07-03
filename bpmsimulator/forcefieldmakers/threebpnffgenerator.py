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
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.tablegenerators.onebpanonbondedpotential as onebpapot
import bpmsimulator.information.threebpndata as threebpndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)

RESOURCES_PATH = pathlib.Path(__file__).parents[0] / "resources"


def update_openmm_element_definitions():
    """"""

    for i, letter_code in enumerate(sorted(threebpndata.BEAD_MASSES.keys())):
        element_name = element_name_from_lettercode(letter_code)
        element_symbol = element_symbol_from_lettercode(letter_code)
        element_number = 1150 + i
        LOGGER.debug(
            "New element: %s , %s , %d", element_name, element_symbol, element_number
        )
        try:
            app.Element(
                element_number,
                element_name,
                element_symbol,
                threebpndata.BEAD_MASSES[letter_code] * unit.dalton,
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
    return "{}-3BPN".format(na_letter_name)


def element_symbol_from_lettercode(na_letter_name):
    """"""
    return "{}1".format(na_letter_name)


def create_bonded_potential():
    """"""
    potential = mm.HarmonicBondForce()
    potential.setForceGroup(1)
    return potential


def create_angle_potential():
    """"""
    potential = mm.HarmonicAngleForce()
    potential.setForceGroup(2)
    return potential


def coloumbic_potential_form():
    """"""
    coulombic_function = """step(r - 0.3) *potential;
    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss"""
    return coulombic_function


def create_coulombic_potential(kappa):
    """"""
    potential = mm.CustomNonbondedForce(coloumbic_potential_form())
    potential.addGlobalParameter("kappa", kappa)
    potential.addGlobalParameter("pi", math.pi)
    potential.addGlobalParameter("permittivity", onebpadata.e_0)

    unit_factor = (
        unit.elementary_charge.conversion_factor_to(unit.coulomb) ** 2
        * unit.meter.conversion_factor_to(unit.nanometer)
        * unit.AVOGADRO_CONSTANT_NA.value_in_unit(unit.mole**-1)
        * unit.joule.conversion_factor_to(unit.kilojoule)
    )

    potential.addGlobalParameter("unitfactor", unit_factor)

    potential.addGlobalParameter("Ss", onebpadata.S_s)
    potential.addPerParticleParameter("charge")
    potential.setCutoffDistance(2.5)
    potential.setNonbondedMethod(potential.CutoffPeriodic)
    potential.setForceGroup(4)
    return potential


def dispersion_potentail_form():
    """"""
    dispersion_function = """4*epsilon*((sigma/r)^12-(sigma/r)^6);
sigma=0.5*(sigma1+sigma2);
epsilon=sqrt(epsilon1*epsilon2)"""
    return dispersion_function


def create_epsilon_parameter():
    """"""
    epsilon_matrix = np.array([0.0])
    flattened_matrix = epsilon_matrix.ravel()
    return mm.Continuous2DFunction(1, 1, flattened_matrix, 0.0, 0.0, 0.0, 0.0)


def create_dispersion_potentail():
    """"""
    potential = mm.CustomNonbondedForce(dispersion_potentail_form())
    potential.addPerParticleParameter("sigma")
    potential.addPerParticleParameter("epsilon")
    potential.setCutoffDistance(2.5)
    potential.setNonbondedMethod(potential.CutoffPeriodic)
    potential.setForceGroup(5)
    return potential


def nonbonded_potential_form():
    """"""
    return """coulomb+ dispersion;
coulomb = 4*epsilon*((sigma/r)^12-(sigma/r)^6);
sigma=0.5*(sigma1+sigma2);
epsilon=sqrt(epsilon1*epsilon2);
dispersion = 4*epsilon*((sigma/r)^12-(sigma/r)^6);
sigma=0.5*(sigma1+sigma2);
epsilon=sqrt(epsilon1*epsilon2)"""


def create_nonbonded_potential():
    """"""
    potential = mm.CustomNonbondedForce(nonbonded_potential_form())
