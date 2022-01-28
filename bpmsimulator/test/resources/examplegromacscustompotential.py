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
KWARGS = {'mdpfiles': {'test': 'filename'}, 'protein_type': '1BPA', 'potentials': {'NONBONDED': potential.onebpa.OnebpaNonbondedPotential(150, 300,
    hydrophobicities={'A': 0.7, 'R': 0.005, 'N': 0.33, 'D': 0.005, 'C': 0.68, 'Q': 0.64, 'E': 0.005, 'G': 0.41, 'H': 0.53, 'I': 0.98, 'L': 1.0, 'K': 0.005, 'M': 0.78, 'F': 1.0, 'P': 0.65, 'S': 0.45, 'T': 0.51, 'W': 0.96, 'Y': 0.82, 'V': 0.94},
    charges={'A': 0, 'R': 1, 'N': 0, 'D': -1, 'C': 0, 'Q': 0, 'E': -1, 'G': 0, 'H': 0, 'I': 0, 'L': 0, 'K': 1, 'M': 0, 'F': 0, 'P': 0, 'S': 0, 'T': 0, 'W': 0, 'Y': 0, 'V': 0},
    repulsions={'A': 10, 'R': 10, 'N': 10, 'D': 10, 'C': 10, 'Q': 10, 'E': 10, 'G': 10, 'H': 10, 'I': 10, 'L': 10, 'K': 10, 'M': 10, 'F': 10, 'P': 10, 'S': 10, 'T': 10, 'W': 10, 'Y': 10, 'V': 10},
    alpha=0.27,
    hydrophobic_strength=13,
    electrostatic_pairs=False,
    electrostatic_interactions={'RR': {'C6': 10, 'C12': 10}, 'RK': {'C6': 10, 'C12': 10}, 'RD': {'C6': 10, 'C12': 10}, 'RE': {'C6': 10, 'C12': 10}, 'KK': {'C6': 10, 'C12': 10}, 'KD': {'C6': 10, 'C12': 10}, 'KE': {'C6': 10, 'C12': 10}, 'DD': {'C6': 10, 'C12': 10}, 'DE': {'C6': 10, 'C12': 10}, 'EE': {'C6': 10, 'C12': 10}, 'RNP': {'C6': 10, 'C12': 10}, 'KNP': {'C6': 10, 'C12': 10}, 'DNP': {'C6': 10, 'C12': 10}, 'ENP': {'C6': 10, 'C12': 10}, 'NPNP': {'C6': 10, 'C12': 10}})}}

return_code = simulationrunner.run_simulation(SIM_TYPE,
                                                              INPUT_FILENAME,
                                                              INPUT_TYPE,
                                                              top_filename=TOP_FILENAME,
                                                              gmx_call=GROMACS_CALL,
                                                              ion_conc=ION_CONC,
                                                              temperature=TEMPERATURE,
                                                              **KWARGS)

LOGGER.info("simulation return code: %s", return_code)

