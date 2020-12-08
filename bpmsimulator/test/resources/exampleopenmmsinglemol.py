# -*- coding: utf-8 -*-
"""
Script to run GROMACS 1BPA simulation.

:Authors:
    Mark Driver <mdd31>
"""

#Default modules
import logging
#System specific modules
import bpmsimulator.openmm.singlemolrunner as singlemolrunner

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
#LOGGER for information from processing
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)

INPUT_FILENAME = "Example.txt"
INPUT_TYPE = "AAstring"
SIMULATION_SETTINGS = {'ion_calc': 150.0, 'temperature': 300.0}
CALCULATION_SETTINGS = {'ntimesteps': 50000000}



PDB_FILE, SIMULATION = singlemolrunner.create_single_mol_sim_from_file(INPUT_FILENAME,
                                                                       **SIMULATION_SETTINGS)

singlemolrunner.run_simulation(SIMULATION, **CALCULATION_SETTINGS)
