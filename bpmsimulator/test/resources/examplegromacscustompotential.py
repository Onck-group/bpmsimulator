# -*- coding: utf-8 -*-
"""
Script to run GROMACS 1BPA simulation.

:Authors:
    Mark Driver <mdd31>
"""

#Default modules
import logging
import bpmsimulator.gromacs.simulationrunner as simulationrunner
import bpmsimulator.classes.potential as potential

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

SIM_TYPE = "singlemol"
GROMACS_CALL = "gmx"
TOP_FILENAME = "polymer.top"
INPUT_FILENAME = "Nup49_lowcharge.txt"
INPUT_TYPE = "AAstring"
ION_CONC = 150
TEMPERATURE = 300
KWARGS = {'mdpfiles': {'test': 'filename'}, 'protein_type': '1BPA', 'potentials': {'NONBONDED': potential.onebpa.OnebpaNonbondedPotential(150, 300)}}

return_code = simulationrunner.run_simulation(SIM_TYPE,
                                                              INPUT_FILENAME,
                                                              INPUT_TYPE,
                                                              top_filename=TOP_FILENAME,
                                                              gmx_call=GROMACS_CALL,
                                                              ion_conc=ION_CONC,
                                                              temperature=TEMPERATURE,
                                                              **KWARGS)

LOGGER.info("simulation return code: %s", return_code)

