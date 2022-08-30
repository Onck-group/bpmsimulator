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
import openmm.app as app
import openmm as mm
from openmm import unit
import bpmsimulator.information.aainformation as bpminf
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.tablegenerators.onebpanonbondedpotential as onebpapot
import bpmsimulator.forcefieldmakers.onebpaanglefitting as angfit
import bpmsimulator.forcefieldmakers.onebpadihedralmaker as dihedralmaker

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)

RESOURCES_PATH = pathlib.Path(__file__).parents[0] / "resources"

TORSION_FILE = (RESOURCES_PATH / "1bpatorsionparameters.csv").absolute().as_posix()

BASIC_FORCEFIELD_FILE = RESOURCES_PATH / "onebpa_forcefield.xml"


def update_openmm_element_definitions():
    """"""

    for i, three_letter in enumerate(sorted(bpminf.AA_LIB.keys())):
        element_name = element_name_from_residuecode(three_letter)
        element_symbol = element_symbol_from_residueinitial(bpminf.AA_LIB[three_letter])
        element_number = 1000 + i
        LOGGER.debug(
            "New element: %s , %s , %d", element_name, element_symbol, element_number
        )
        try:
            app.Element(
                element_number,
                element_name,
                element_symbol,
                onebpadata.mass * unit.dalton,
            )
        except ValueError as val_err:
            if "Duplicate" in val_err.args[0]:
                LOGGER.warn("Attempted to overwirte element definition.")
                continue
            else:
                raise val_err
    LOGGER.info("updated Element definitions")


def element_name_from_residuecode(aa_threeletter_name):
    """"""
    return "{}-1BPA".format(aa_threeletter_name)


def element_symbol_from_residueinitial(aa_oneletter_code):
    """"""
    return "{}1".format(aa_oneletter_code)


def atomtype_definitions():
    """"""
    # particle_file
    # elements = [app.Element(number, name, symbol, mass)]

    atom_type_defs = [
        {"name": key, "class": key, "mass": onebpadata.mass}
        for key in bpminf.RES_LIB.keys()
    ]

    return atom_type_defs


def create_forcefield():
    """"""
    basic_forcefield = app.ForceField(BASIC_FORCEFIELD_FILE)
    return basic_forcefield


def create_angle_potential():
    """"""
    angle_potential = mm.CustomCompoundBondForce(3, angle_potential_form())
    angle_potential.addPerBondParameter("pottype")
    angle_potential.addTabulatedFunction("angpotfunc", create_2D_angle_function())
    angle_potential.setForceGroup(2)
    return angle_potential


def angle_potential_form():
    """"""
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
    tabulated_data = [
        angle_data["G"],
        angle_data["P"],
        angle_data["X"],
        angle_data["GP"],
        angle_data["PP"],
        angle_data["XP"],
    ]
    flattened_array = np.array(tabulated_data).T.ravel()
    return mm.Continuous2DFunction(6, 18001, flattened_array, 0, 5, 0.0, math.pi)


def angle_table_data():
    """"""
    return angfit.tabulated_potential_information()


def dihedral_potential_form():
    """"""
    return """a1 * sin(theta) + a2 * cos(theta) + a3 * sin(2* theta) + a4 * cos(2*theta) + a5 * sin(3 * theta) + a6 * cos(3 * theta) + a7 * sin(4 * theta) + a8 * cos(4 * theta) + a9 * sin(5 * theta) + a10 * cos(5 * theta) + a11 * sin(6 * theta) + a12 * cos(6 * theta) + a13"""


def dihedral_potential_parameters():
    """Read and format dihedral potential parameters from data file.

    Returns
    -------
    dict of dicts
        Torsion type: parameter dict. Parameter dict contains parameter
        name:value pairs.

    """
    potential_table = pandas.read_csv(TORSION_FILE, sep="\t", index_col=0)
    # replace "-" with value of 0.0.
    coefficient_dict = potential_table.replace("-", 0.0).T.to_dict()
    return coefficient_dict


def create_torsion_potential():
    """"""
    torsion_force = mm.CustomTorsionForce(dihedral_potential_form())
    for i in range(13):
        torsion_force.addPerTorsionParameter("a{}".format(i + 1))
    torsion_force.setForceGroup(3)
    return torsion_force


def tabulated_dihedral_potential_form():
    """"""
    return "dihedpotfunc(pottype,-dihedral(p1,p2,p3,p4))"


def create_tabulated_torsion_potential():
    """"""
    dihedral_potential = mm.CustomCompoundBondForce(
        4, tabulated_dihedral_potential_form()
    )
    dihedral_potential.addPerBondParameter("pottype")
    dihedral_potential.addTabulatedFunction(
        "dihedpotfunc", dihedralmaker.create_2D_dihedral_function()
    )
    dihedral_potential.setForceGroup(3)
    return dihedral_potential


def coloumbic_potential_form():
    """"""
    coulombic_function = """step(r - 0.3) *potential;
    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z) """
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
    potential.addGlobalParameter("z", onebpadata.z)
    potential.addPerParticleParameter("charge")
    potential.setCutoffDistance(5.0)
    potential.setNonbondedMethod(potential.CutoffPeriodic)
    potential.setForceGroup(4)
    return potential


def linear_dispersion_form():
    """"""
    dispersion_function = """epsdepterm + epsrepterm ;
epsdepterm = epsilon * ( gterm + (0.3 -r)* dgterm );
epsrepterm = epsrep *(hterm + (0.3-r)* dhterm);
epsilon = epsHP * ((epsilon1 * epsilon2)^alpha)^0.5;
"""
    return dispersion_function


def create_linear_dispersion_potential():
    """"""
    potential = mm.CustomNonbondedForce(linear_dispersion_form())
    potential.addGlobalParameter("epsrep", onebpadata.eps_rep_v1)
    potential.addGlobalParameter("sigma", onebpadata.sigma)
    potential.addGlobalParameter("alpha", onebpadata.DEFAULT_ALPHA_V1)
    potential.addGlobalParameter("epsHP", onebpadata.DEFAULT_eps_HP_v1)
    potential.addGlobalParameter(
        "gterm", onebpapot.nonbondcalc.g_ali(0.3, onebpadata.sigma)
    )
    potential.addGlobalParameter(
        "dgterm", onebpapot.nonbondcalc.dg_ali(0.3, onebpadata.sigma)
    )
    potential.addGlobalParameter(
        "hterm", onebpapot.nonbondcalc.h_ali(0.3, onebpadata.sigma)
    )
    potential.addGlobalParameter(
        "dhterm", onebpapot.nonbondcalc.dh_ali(0.3, onebpadata.sigma)
    )
    potential.addPerParticleParameter("epsilon")
    potential.setCutoffDistance(0.3)
    potential.setNonbondedMethod(potential.CutoffPeriodic)
    return potential


def inner_dispersion_form():
    """"""
    dispersion_function = """step(r-0.3)*(psdepterm + epsrepterm);
epsdepterm = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
epsrepterm = epsrep *(sigma / r)^8;
epsilon = epsHP * ((epsilon1 * epsilon2)^alpha)^0.5;
"""
    return dispersion_function


def create_inner_dispersion_potential():
    """"""
    potential = mm.CustomNonbondedForce(inner_dispersion_form())
    potential.addGlobalParameter("epsrep", onebpadata.eps_rep_v1)
    potential.addGlobalParameter("sigma", onebpadata.sigma)
    potential.addGlobalParameter("alpha", onebpadata.DEFAULT_ALPHA_V1)
    potential.addGlobalParameter("epsHP", onebpadata.DEFAULT_eps_HP_v1)
    potential.addPerParticleParameter("epsilon")
    potential.setCutoffDistance(0.6)
    potential.setNonbondedMethod(potential.CutoffPeriodic)
    return potential


def outer_dispersion_form():
    """"""
    dispersion_function = """step(r-sigma) * potential;
    potential = (epsrep - epsilon)* (sigma/ r)^8; 
    epsilon = epsHP * ((epsilon1 * epsilon2)^alpha)^0.5;
"""
    return dispersion_function


def create_outer_dispersion_potential():
    """"""
    potential = mm.CustomNonbondedForce(outer_dispersion_form())
    potential.addGlobalParameter("epsrep", onebpadata.eps_rep_v1)
    potential.addGlobalParameter("sigma", onebpadata.sigma)
    potential.addGlobalParameter("alpha", onebpadata.DEFAULT_ALPHA_V1)
    potential.addGlobalParameter("epsHP", onebpadata.DEFAULT_eps_HP_v1)
    potential.addPerParticleParameter("epsilon")
    potential.setCutoffDistance(2.5)
    potential.setNonbondedMethod(potential.CutoffPeriodic)
    return potential


def dispersion_potentail_form():
    """"""
    dispersion_function = """linpot + innerpot + outpot;
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );
linepsrep = epsrep *(hterm + (0.3-r)* dhterm);
innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);
innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
innerepsrep = epsrep *(sigma / r)^8;
outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; 
epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;
"""
    return dispersion_function


def create_dispersion_potentail():
    """"""
    potential = mm.CustomNonbondedForce(dispersion_potentail_form())
    potential.addGlobalParameter("epsrep", onebpadata.eps_rep_v1)
    potential.addGlobalParameter("sigma", onebpadata.sigma)
    potential.addGlobalParameter("alpha", onebpadata.DEFAULT_ALPHA_V1)
    potential.addGlobalParameter("epsHP", onebpadata.DEFAULT_eps_HP_v1)
    potential.addGlobalParameter(
        "gterm", onebpapot.nonbondcalc.g_ali(0.3, onebpadata.sigma)
    )
    potential.addGlobalParameter(
        "dgterm", onebpapot.nonbondcalc.dg_ali(0.3, onebpadata.sigma)
    )
    potential.addGlobalParameter(
        "hterm", onebpapot.nonbondcalc.h_ali(0.3, onebpadata.sigma)
    )
    potential.addGlobalParameter(
        "dhterm", onebpapot.nonbondcalc.dh_ali(0.3, onebpadata.sigma)
    )
    potential.addPerParticleParameter("epsi")
    potential.setCutoffDistance(2.5)
    potential.setNonbondedMethod(potential.CutoffPeriodic)
    potential.setForceGroup(5)
    return potential


def nonbonded_potential_form():
    """"""
    return """step(2.5-r)* dispersion + coulombic;
dispersion = linpot + innerpot + outpot;
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );
linepsrep = epsrep *(hterm + (0.3-r)* dhterm);
innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);
innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
innerepsrep = epsrep *(sigma / r)^8;
outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; 
epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;
coulombic = step(r - 0.3) *cpotential;
cpotential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z)
"""


def create_nonbondedpotetial(kappa):
    """"""
    potential = mm.CustomNonbondedForce(nonbonded_potential_form())
    potential.addGlobalParameter("epsrep", onebpadata.eps_rep_v1)
    potential.addGlobalParameter("sigma", onebpadata.sigma)
    potential.addGlobalParameter("alpha", onebpadata.DEFAULT_ALPHA_V1)
    potential.addGlobalParameter("epsHP", onebpadata.DEFAULT_eps_HP_v1)
    potential.addGlobalParameter(
        "gterm", onebpapot.nonbondcalc.g_ali(0.3, onebpadata.sigma)
    )
    potential.addGlobalParameter(
        "dgterm", onebpapot.nonbondcalc.dg_ali(0.3, onebpadata.sigma)
    )
    potential.addGlobalParameter(
        "hterm", onebpapot.nonbondcalc.h_ali(0.3, onebpadata.sigma)
    )
    potential.addGlobalParameter(
        "dhterm", onebpapot.nonbondcalc.dh_ali(0.3, onebpadata.sigma)
    )
    potential.addPerParticleParameter("epsi")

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
    potential.addGlobalParameter("z", onebpadata.z)
    potential.addPerParticleParameter("charge")
    potential.setCutoffDistance(5.0)
    potential.setNonbondedMethod(potential.CutoffPeriodic)
    potential.setForceGroup(4)
    return potential


def cation_pi_potential_form():
    """"""
    cation_pi_function = """epsilon * (linpot + outpot);
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = ( gterm + (0.3 -r)* dgterm );
linepsrep = (hterm + (0.3-r)* dhterm);
outpot = step(r-0.3) * (3*(sigma / r)^8 -4 * (sigma / r)^6);
epsilon = epscatpimap(epscat1, epscat2);
"""
    return cation_pi_function


def create_cation_pi_parameter_function():
    """Continuous 2D function for Cation pi interaction epsilon values.

    Returns
    -------
    None.

    """

    epsilon_matrix = np.array(
        [
            [0.0, 0.0, 1.79, 3.13, 4.26],
            [0.0, 0.0, 4.3, 5.0, 6.7],
            [1.79, 4.3, 0.0, 0.0, 0.0],
            [3.13, 5.0, 0.0, 0.0, 0.0],
            [4.26, 6.7, 0.0, 0.0, 0.0],
        ]
    )
    flattened_matrix = epsilon_matrix.ravel()
    return mm.Continuous2DFunction(5, 5, flattened_matrix, 0.0, 4.0, 0.0, 4.0)


def create_cation_pi_potential():
    """"""
    potential = mm.CustomNonbondedForce(cation_pi_potential_form())
    sigma = onebpadata.original_r_catpi
    potential.addGlobalParameter("sigma", sigma)
    potential.addGlobalParameter("gterm", onebpapot.g_catpi(0.3, sigma))
    potential.addGlobalParameter("dgterm", onebpapot.dg_catpi(0.3, sigma))
    potential.addGlobalParameter("hterm", onebpapot.h_catpi(0.3, sigma))
    potential.addGlobalParameter("dhterm", onebpapot.dh_catpi(0.3, sigma))
    potential.addPerParticleParameter("epscat")
    # TODO add continuous 2D function to store parameters.
    potential.addTabulatedFunction("epscatpimap", create_cation_pi_parameter_function())
    potential.setCutoffDistance(2.5)
    potential.setNonbondedMethod(potential.CutoffPeriodic)
    potential.setForceGroup(6)
    return potential


def bonded_force_details():
    """"""
    return {
        "k": onebpadata.K_b * unit.kilojoule_per_mole / (unit.nanometer) ** 2,
        "bl": onebpadata.bl * unit.nanometer,
    }
