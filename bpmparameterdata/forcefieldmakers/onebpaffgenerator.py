# -*- coding: utf-8 -*-
"""
1BPA OpenMM forcefield XML maker.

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
import bpmparameterdata.information as bpminf
import bpmparameterdata.onebpadata as onebpadata
import bpmparameterdata.forcefieldmakers.onebpaanglefitting as angfit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)

RESOURCES_PATH = pathlib.Path(__file__).parents[0] / "resources"

TORSION_FILE = (RESOURCES_PATH /"1bpatorsionparameters.csv").absolute().as_posix()

BASIC_FORCEFIELD_FILE = (RESOURCES_PATH / "onebpa_forcefield.xml")


def update_openmm_element_definitions():
    ""
    
    for i, three_letter in enumerate(sorted(bpminf.AA_LIB.keys())):
        element_name = element_name_from_residuecode(three_letter)
        element_symbol = element_symbol_from_residueinitial(bpminf.AA_LIB[three_letter])
        element_number = 1000 + i
        LOGGER.debug("New element: %s , %s , %d", element_name, element_symbol, element_number)
        try:
            app.Element(element_number, element_name, element_symbol, onebpadata.mass * unit.dalton)
        except ValueError as val_err:
            if "Duplicate" in val_err.args[0]:
                LOGGER.warn("Attempted to overwirte element definition.")
                continue
            else:
                raise val_err
    LOGGER.info("updated Element definitions")
    

def element_name_from_residuecode(aa_threeletter_name):
    ""
    return "{}-1BPA".format(aa_threeletter_name)

def element_symbol_from_residueinitial(aa_oneletter_code):
    ""
    return "{}1".format(aa_oneletter_code)


def atomtype_definitions():
    ""
    # particle_file
    # elements = [app.Element(number, name, symbol, mass)]
    
    atom_type_defs = [{'name':key, 'class':key, 'mass':onebpadata.mass}
                      for key in  bpminf.RES_LIB.keys()]
    
    return atom_type_defs


def create_forcefield():
    ""
    basic_forcefield = app.ForceField(BASIC_FORCEFIELD_FILE)
    return basic_forcefield
    

def create_angle_potential():
    ""
    angle_potential = mm.CustomCompoundBondForce(3, angle_potential_form())
    angle_potential.addPerBondParameter("pottype")
    angle_potential.addTabulatedFunction("angpotfunc", create_2D_angle_function())
    return angle_potential


def angle_potential_form():
    ""
    return "angpotfunc(pottype,angle(p1,p2,p3))"

def create_2D_angle_function():
    """Continuous2Dfunction construction for angle.
    
    Based on answer to issue: https://github.com/openmm/openmm/issues/1434 . 
    

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    angle_data = angle_table_data()
    tabulated_data = [angle_data["G"],
                      angle_data["P"],
                      angle_data["X"],
                      angle_data["GP"],
                      angle_data["PP"],
                      angle_data["XP"],]
    flattened_array = np.array(tabulated_data).T.ravel()
    return mm.Continuous2DFunction(6, 18001, flattened_array, 0, 5, 0.0, math.pi)

def angle_table_data():
    ""
    return angfit.tabulated_potential_information()
    
    
def dihedral_potential_form():
    ""
    return """a1 * sin(theta) + a2 * cos(thetα) + a3 * sin(2 * thetα) + a4 * cos(2 * thetα)+
a5 * sin(3 * thetα) + a6 * cos(3* thetα) + a7 * sin(4 * thetα) + a8 * cos(4 * thetα) + a9 * sin(5* thetα)+
a10 * cos(5 * thetα) + a11 * sin(6 * thetα) + a12 * cos(6 * thetα) + a13"""


def dihedral_potential_parameters():
    """Read and format dihedral potential parameters from data file.

    Returns
    -------
    dict of dicts
        Torsion type: parameter dict. Parameter dict contains parameter
        name:value pairs.

    """
    potential_table = pandas.read_csv(TORSION_FILE,sep="\t", index_col=0)
    #replace "-" with value of 0.0. 
    coefficient_dict = potential_table.replace("-",0.0).T.to_dict()
    return coefficient_dict

def create_torsion_potential():
    ""
    torsion_force = mm.CustomTorsionForce(dihedral_potential_form())
    for i in range(13):
        torsion_force.addPerTorsionParameter("a{}".format(i+1))
    return torsion_force
    

def coloumbic_potential_form():
    ""
    coulombic_function = """(charge1 * charge2 )/ (factor * )"""

def inner_dispersion_form():
    ""

def outer_dispersion_form():
    ""
    
def non_bonded_forces():
    ""

def non_bonded_potential_form():
    ""
    ""
    lj_68_function = ""
    lj_terms = ""
    coulombic_function = ""
    coulombic_terms = ""
    non_bonded_function = "{} + {} ; {} ; {}".format(lj_68_function, coulombic_function, lj_terms, coulombic_terms)
    return non_bonded_function


def bonded_force_details():
    ""
    return {"k":onebpadata.K_b * unit.kilojoule_per_mole/ (unit.nanometer)**2,
            "bl":onebpadata.bl * unit.nanometer}

def create_nonbonded_force():
    ""
    non_bonded_force = mm.CustomNonbondedForce()
    