# -*- coding: utf-8 -*-
"""
Script to run GROMACS 1BPA simulation.

:Authors:
    Mark Driver <mdd31>
"""

#Default modules
import logging
import bpmsimulationrunner.utils.systemcaller as systemcaller
from subprocess import CalledProcessError
#System specific modules
import bpmsystemassembler.singlemolecule.onebpaproteinassembler as systemassembler
import bpmsimulationrunner.gromacs.singlemolrunner as singlemolrunner

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
#LOGGER for information from processing
STATUS_LOGGER = logging.getLogger("Calculation status")
LOGGER.setLevel(logging.INFO)

GROMACS_CALL = "gmx"
TOP_FILENAME = ""
INPUT_FILENAME = ""
INPUT_TYPE = "AAstring"

GROMACS_CALLS = singlemolrunner.create_full_commands_from_input_structure(INPUT_FILENAME,
                                                                          INPUT_TYPE,
                                                                          top_filename=TOP_FILENAME,
                                                                          gmx_call=GROMACS_CALL)


try:
    STATUS_LOGGER.info("Setup complete, starting calculations")
    editconf_call = systemcaller.call_program(GROMACS_CALLS["editconf"])
    STATUS_LOGGER.info("Completed editconf step:\n%s", editconf_call.stdout.decode("UTF-8"))
    em_grompp_call = systemcaller.call_program(GROMACS_CALLS["em_grompp"])
    STATUS_LOGGER.info("Completed EM GROMPP step:\n%s", em_grompp_call.stdout.decode("UTF-8"))
    em_mdrun_call = systemcaller.call_program(GROMACS_CALLS["em_mdrun"])
    STATUS_LOGGER.info("Completed EM MDRUN step:\n%s", em_mdrun_call.stdout.decode("UTF-8"))
    eq_grompp_call = systemcaller.call_program(GROMACS_CALLS["eq_grompp"])
    STATUS_LOGGER.info("Completed EQ GROMPP step:\n%s", eq_grompp_call.stdout.decode("UTF-8"))
    eq_mdrun_call = systemcaller.call_program(GROMACS_CALLS["eq_mdrun"])
    STATUS_LOGGER.info("Completed EQ MDRUN step:\n%s", eq_mdrun_call.stdout.decode("UTF-8"))
    md_grompp_call = systemcaller.call_program(GROMACS_CALLS["md_grompp"])
    STATUS_LOGGER.info("Completed MD GROMPP step:\n%s", md_grompp_call.stdout.decode("UTF-8"))
    md_mdrun_call = systemcaller.call_program(GROMACS_CALLS["md_mdrun"])
    STATUS_LOGGER.info("Completed MD MDRUN step:\n%s", md_mdrun_call.stdout.decode("UTF-8"))
except CalledProcessError as err:
    STATUS_LOGGER.error("Error when running command, CAlculation stopped.")
    STATUS_LOGGER.info("Error: %s", err)
    
finally:
    STATUS_LOGGER.info("Process exit")