# -*- coding: utf-8 -*-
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

GROMACS_CALL = "gmx"
TOP_FILENAME = "polymer.top"
INPUT_FILENAME = "Nup49_lowcharge.txt"
INPUT_TYPE = "AAstring"
ION_CONC = 150
TEMPERATURE = 300
MDP_FILES = {'test': 'filename'}
KWARGS = {'protein_type': '1BPA'}

GROMACS_CALLS = singlemolrunner.create_full_commands_from_input_structure(INPUT_FILENAME,
                                                                          INPUT_TYPE,
                                                                          top_filename=TOP_FILENAME,
                                                                          gmx_call=GROMACS_CALL,
                                                                          ion_conc=ION_CONC,
                                                                          temperature=TEMPERATURE,
                                                                          mdpfiles=MDP_FILES,
                                                                          **KWARGS)

STATUS_LOGGER.info("GROMACS calls:")
STATUS_LOGGER.info(GROMACS_CALLS)


try:
    STATUS_LOGGER.info("Setup complete, starting calculations")
    editconf_call = systemcaller.call_program(GROMACS_CALLS["editconf"])
    STATUS_LOGGER.info("Completed editconf step errors:\n%s", editconf_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed editconf step:\n%s", editconf_call.stdout.decode("UTF-8"))
    em_grompp_call = systemcaller.call_program(GROMACS_CALLS["em_grompp"])
    STATUS_LOGGER.info("Completed EM GROMPP step errors:\n%s", em_grompp_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EM GROMPP step:\n%s", em_grompp_call.stdout.decode("UTF-8"))
    em_mdrun_call = systemcaller.call_program(GROMACS_CALLS["em_mdrun"])
    STATUS_LOGGER.info("Completed EM MDRUN step errors:\n%s", em_mdrun_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EM MDRUN step:\n%s", em_mdrun_call.stdout.decode("UTF-8"))
    eq_grompp_call = systemcaller.call_program(GROMACS_CALLS["eq_grompp"])
    STATUS_LOGGER.info("Completed EQ GROMPP step errors:\n%s", eq_grompp_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EQ GROMPP step:\n%s", eq_grompp_call.stdout.decode("UTF-8"))
    eq_mdrun_call = systemcaller.call_program(GROMACS_CALLS["eq_mdrun"])
    STATUS_LOGGER.info("Completed EQ MDRUN step errors:\n%s", eq_mdrun_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EQ MDRUN step:\n%s", eq_mdrun_call.stdout.decode("UTF-8"))
    md_grompp_call = systemcaller.call_program(GROMACS_CALLS["md_grompp"])
    STATUS_LOGGER.info("Completed MD GROMPP step errors:\n%s", md_grompp_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed MD GROMPP step:\n%s", md_grompp_call.stdout.decode("UTF-8"))
    md_mdrun_call = systemcaller.call_program(GROMACS_CALLS["md_mdrun"])
    STATUS_LOGGER.info("Completed MD MDRUN step errors:\n%s", md_mdrun_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed MD MDRUN step:\n%s", md_mdrun_call.stdout.decode("UTF-8"))
except CalledProcessError as err:
    STATUS_LOGGER.error("Error when running command, Calculation stopped.")
    STATUS_LOGGER.info("Error: %s", err)
    
finally:
    STATUS_LOGGER.info("Process exit")
