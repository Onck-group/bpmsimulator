# -*- coding: utf-8 -*-
"""
Writes python script for undertaking MD simulation with GROMACS.

Input commands

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.information.threespndata as threespndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_gromacs_run_script(input_filename, out_filename, **kwargs):
    ""
    file_contents = generate_gromacs_run_data(input_filename, **kwargs)
    with open(out_filename, "w") as out_file:
        out_file.write(file_contents)


def generate_gromacs_run_data(input_filename, **kwargs):
    ""
    contents = generate_setup_section(input_filename, **kwargs)
    contents += generate_sys_assembly_section(**kwargs)
    contents += generate_calculation_section(**kwargs)
    return contents
    

def generate_setup_section(input_filename, gmx_call="gmx", top_filename="polymer.top", input_type="AAstring",
                           ion_conc=150, temperature=300, **kwargs):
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
    if isinstance(gmx_call, str):
        gmx_call = '"{}"'.format(gmx_call)
    mdp_files = None
    if input_type == "NAstring":
        mdp_files =kwargs.pop("mdpfiles", threespndata.get_mdp_filenames())
    else:
        mdp_files = kwargs.pop("mdpfiles", onebpadata.get_mdp_filenames())
    protein_type = kwargs.pop("protein_type", "1BPA")
    loading = '''# -*- coding: utf-8 -*-
"""
Script to run GROMACS 1BPA simulation.

:Authors:
    Mark Driver <mdd31>
"""

#Default modules
import logging
import bpmsimulator.utils.systemcaller as systemcaller
from subprocess import CalledProcessError
#System specific modules
import bpmsimulator.gromacs.singlemolrunner as singlemolrunner

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
#LOGGER for information from processing
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)

GROMACS_CALL = {}
TOP_FILENAME = "{}"
INPUT_FILENAME = "{}"
INPUT_TYPE = "{}"
ION_CONC = {}
TEMPERATURE = {}
MDP_FILES = {}
KWARGS = {}

'''.format(gmx_call, top_filename, input_filename, input_type,
           ion_conc, temperature, mdp_files, {"protein_type":protein_type})
    return loading
    
def generate_sys_assembly_section(**kwargs):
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
    
    return """GROMACS_CALLS = singlemolrunner.create_full_commands_from_input_structure(INPUT_FILENAME,
                                                                          INPUT_TYPE,
                                                                          top_filename=TOP_FILENAME,
                                                                          gmx_call=GROMACS_CALL,
                                                                          ion_conc=ION_CONC,
                                                                          temperature=TEMPERATURE,
                                                                          mdpfiles=MDP_FILES,
                                                                          **KWARGS)

STATUS_LOGGER.info("GROMACS calls:")
STATUS_LOGGER.info(GROMACS_CALLS)
"""
    
def generate_calculation_section(**kwargs):
    """Generate calculation section, where subprocess calls are located.
    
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

try:
    STATUS_LOGGER.info("Setup complete, starting calculations")
    editconf_call = systemcaller.call_program(GROMACS_CALLS["editconf"])
    STATUS_LOGGER.info("Completed editconf step errors:\\n%s", editconf_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed editconf step:\\n%s", editconf_call.stdout.decode("UTF-8"))
    em_grompp_call = systemcaller.call_program(GROMACS_CALLS["em_grompp"])
    STATUS_LOGGER.info("Completed EM GROMPP step errors:\\n%s", em_grompp_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EM GROMPP step:\\n%s", em_grompp_call.stdout.decode("UTF-8"))
    em_mdrun_call = systemcaller.call_program(GROMACS_CALLS["em_mdrun"])
    STATUS_LOGGER.info("Completed EM MDRUN step errors:\\n%s", em_mdrun_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EM MDRUN step:\\n%s", em_mdrun_call.stdout.decode("UTF-8"))
    eq_grompp_call = systemcaller.call_program(GROMACS_CALLS["eq_grompp"])
    STATUS_LOGGER.info("Completed EQ GROMPP step errors:\\n%s", eq_grompp_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EQ GROMPP step:\\n%s", eq_grompp_call.stdout.decode("UTF-8"))
    eq_mdrun_call = systemcaller.call_program(GROMACS_CALLS["eq_mdrun"])
    STATUS_LOGGER.info("Completed EQ MDRUN step errors:\\n%s", eq_mdrun_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EQ MDRUN step:\\n%s", eq_mdrun_call.stdout.decode("UTF-8"))
    md_grompp_call = systemcaller.call_program(GROMACS_CALLS["md_grompp"])
    STATUS_LOGGER.info("Completed MD GROMPP step errors:\\n%s", md_grompp_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed MD GROMPP step:\\n%s", md_grompp_call.stdout.decode("UTF-8"))
    md_mdrun_call = systemcaller.call_program(GROMACS_CALLS["md_mdrun"])
    STATUS_LOGGER.info("Completed MD MDRUN step errors:\\n%s", md_mdrun_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed MD MDRUN step:\\n%s", md_mdrun_call.stdout.decode("UTF-8"))
except CalledProcessError as err:
    STATUS_LOGGER.error("Error when running command, Calculation stopped.")
    STATUS_LOGGER.info("Error: %s", err)
    
finally:
    STATUS_LOGGER.info("Process exit")
"""