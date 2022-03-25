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
    hydrophobicities={'A': 0.7, 'R': 0.01, 'N': 0.28, 'D': 0.005, 'C': 0.68, 'Q': 0.55, 'E': 0.005, 'G': 0.45, 'H': 0.56, 'I': 0.98, 'L': 1.0, 'K': 0.01, 'M': 0.78, 'F': 1.0, 'P': 0.67, 'S': 0.44, 'T': 0.43, 'W': 0.95, 'Y': 0.95, 'V': 0.94},
    charges={'A': 0, 'R': 1, 'N': 0, 'D': -1, 'C': 0, 'Q': 0, 'E': -1, 'G': 0, 'H': 0, 'I': 0, 'L': 0, 'K': 1, 'M': 0, 'F': 0, 'P': 0, 'S': 0, 'T': 0, 'W': 0, 'Y': 0, 'V': 0},
    repulsions={'C': 5.0, 'D': 5.0, 'S': 5.0, 'Q': 5.0, 'K': 5.0, 'I': 5.0, 'P': 5.0, 'T': 5.0, 'F': 5.0, 'N': 5.0, 'G': 5.0, 'H': 5.0, 'L': 5.0, 'R': 5.0, 'W': 5.0, 'A': 5.0, 'V': 5.0, 'E': 5.0, 'Y': 5.0, 'M': 5.0},
    alpha=0.15,
    hydrophobic_strength=6.5,
    electrostatic_pairs=False,
    electrostatic_interactions={'RR': {'C6': 5, 'C12': 5}, 'RK': {'C6': 5, 'C12': 5}, 'RD': {'C6': 5, 'C12': 5}, 'RE': {'C6': 5, 'C12': 5}, 'KK': {'C6': 5, 'C12': 5}, 'KD': {'C6': 5, 'C12': 5}, 'KE': {'C6': 5, 'C12': 5}, 'DD': {'C6': 5, 'C12': 5}, 'DE': {'C6': 5, 'C12': 5}, 'EE': {'C6': 5, 'C12': 5}},
    nonbonded_pairs=False,
    nonbonded_interactions=None)}}

return_code = simulationrunner.run_simulation(SIM_TYPE,
                                                              INPUT_FILENAME,
                                                              INPUT_TYPE,
                                                              top_filename=TOP_FILENAME,
                                                              gmx_call=GROMACS_CALL,
                                                              ion_conc=ION_CONC,
                                                              temperature=TEMPERATURE,
                                                              **KWARGS)

LOGGER.info("simulation return code: %s", return_code)

