# -*- coding: utf-8 -*-
"""
Writes python script for undertaking MD simulation with OpenMM.

Input commands

:Authors:
    Mark Driver <mdd31>
"""

import logging


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_openmm_run_script(input_filename, out_filename,
                             simulation_settings, calculation_details,
                             **kwargs):
    ""
    file_contents = generate_openmm_run_data(input_filename,
                                              simulation_settings, calculation_details,
                                              **kwargs)
    with open(out_filename, "w") as out_file:
        out_file.write(file_contents)


def generate_openmm_run_data(input_filename, simulation_settings, calculation_details,
                             **kwargs):
    ""
    contents = generate_setup_section(input_filename,
                                      simulation_settings, calculation_details,
                                      **kwargs)
    contents += generate_sys_assembly_section(**kwargs)
    contents += generate_calculation_section(**kwargs)
    return contents

def generate_setup_section(input_filename,
                           simulation_settings, calculation_details,
                           input_type="AAstring"):
    """Generate setup section, defining imports, loggers and other required parts.
    
    Imports vary depending on requirements in system assembly section.

    Parameters
    ----------
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    str
        DESCRIPTION.

    """
    
    module = ""
    if input_type =="AAstring":
        module = "import bpmsimulator.openmm.singlemolrunner as singlemolrunner"
    
    setup_section = '''# -*- coding: utf-8 -*-
"""
Script to run GROMACS 1BPA simulation.

:Authors:
    Mark Driver <mdd31>
"""

#Default modules
import logging
#System specific modules
{}

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
#LOGGER for information from processing
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)

INPUT_FILENAME = "{}"
INPUT_TYPE = "{}"
SIMULATION_SETTINGS = {}
CALCULATION_SETTINGS = {}


'''.format(module, input_filename, input_type, str(simulation_settings), str(calculation_details))
    
    return setup_section
    
def generate_sys_assembly_section(input_type="AAstring", **kwargs):
    """Variable construction per system type.

    Parameters
    ----------
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    str
        DESCRIPTION.

    """
    assembly_section = """"""
    if input_type == "AAstring":
        assembly_section = """
PDB_FILE, SIMULATION = singlemolrunner.create_single_mol_sim_from_file(INPUT_FILENAME,
                                                                       **SIMULATION_SETTINGS)
"""
    
    return assembly_section

def generate_calculation_section(**kwargs):
    """Generate calculation section, where predefined arguments are fed into calculation.
    
    Contains logging statements to make sure information is recorded.

    Parameters
    ----------
    **kwargs : TYPE
        None currently useable.

    Returns
    -------
    str
        calculation section.

    """
    
    return """
singlemolrunner.run_simulation(SIMULATION, **CALCULATION_SETTINGS)
"""