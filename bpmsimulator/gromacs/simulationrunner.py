# -*- coding: utf-8 -*-
"""
Script for running GROMACS calculations.

Acts as further abstraction layer to make python script writing more generic,
and allows processing to be more complex.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.utils.systemcaller as systemcaller
from subprocess import CalledProcessError
import bpmsimulator.gromacs.singlemolrunner as singlemolrunner


logging.basicConfig()
#LOGGER for debugging operations
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
#LOGGER for information from processing simulation
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)


def run_simulation(sim_type, INPUT_FILENAME, INPUT_TYPE,
                         top_filename, gmx_call,
                         ion_conc, temperature,
                         **kwargs):
    ""
    
    gromacs_calls = create_gromacs_calls(sim_type, INPUT_FILENAME, INPUT_TYPE, 
                                         top_filename, gmx_call, 
                                         ion_conc, temperature, **kwargs)

def create_gromacs_calls(sim_type, INPUT_FILENAME, INPUT_TYPE,
                         top_filename, gmx_call,
                         ion_conc, temperature,
                         **kwargs):
    
    gromacs_calls = {}
    if sim_type == "singlemol":
        gromacs_calls = singlemolrunner.create_full_commands_from_input_structure(INPUT_FILENAME,
                                                                          INPUT_TYPE,
                                                                          top_filename=top_filename,
                                                                          gmx_call=gmx_call,
                                                                          ion_conc=ion_conc,
                                                                          temperature=temperature,
                                                                          **kwargs)

    STATUS_LOGGER.info("GROMACS calls:")
    STATUS_LOGGER.info(gromacs_calls)
    return gromacs_calls


def run_simulation(sim_type, gromacs_calls):
    ""
    
    

def run_single_mol_simulation(GROMACS_CALLS):
    """Run GROMACS single molecule protocol.
    

    Parameters
    ----------
    GROMACS_CALLS : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    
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
        return 1
    finally:
        STATUS_LOGGER.info("Process exit")
        return 0