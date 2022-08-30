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
    hydrophobicities={'A': 0.7, 'R': 0.01, 'N': 0.28, 'D': 0.005, 'C': 0.68, 'Q': 0.55, 'E': 0.005, 'G': 0.45, 'H': 0.56, 'I': 0.98, 'L': 1.0, 'K': 0.01, 'M': 0.78, 'F': 1.0, 'P': 0.67, 'S': 0.44, 'T': 0.43, 'W': 0.95, 'Y': 0.95, 'V': 0.94, 'FA': 0.00022868608421681196, 'FR': 3.2669440602401713e-06, 'FN': 9.147443368672481e-05, 'FD': 1.6334720301200856e-06, 'FC': 0.00022215219609633167, 'FQ': 0.00017968192331320945, 'FE': 1.6334720301200856e-06, 'FG': 0.0001470124827108077, 'FH': 0.00018294886737344962, 'FI': 0.0003201605179035368, 'FL': 0.00032669440602401713, 'FK': 3.2669440602401713e-06, 'FM': 0.00025482163669873336, 'FF': 0.00032669440602401713, 'FP': 0.00021888525203609148, 'FS': 0.00014374553865056754, 'FT': 0.00014047859459032737, 'FW': 0.00031035968572281627, 'FY': 0.00031035968572281627, 'FV': 0.0003070927416625761},
    charges={'A': 0, 'R': 1, 'N': 0, 'D': -1, 'C': 0, 'Q': 0, 'E': -1, 'G': 0, 'H': 0, 'I': 0, 'L': 0, 'K': 1, 'M': 0, 'F': 0, 'P': 0, 'S': 0, 'T': 0, 'W': 0, 'Y': 0, 'V': 0, 'FA': 0, 'FR': 1, 'FN': 0, 'FD': -1, 'FC': 0, 'FQ': 0, 'FE': -1, 'FG': 0, 'FH': 0, 'FI': 0, 'FL': 0, 'FK': 1, 'FM': 0, 'FF': 0, 'FP': 0, 'FS': 0, 'FT': 0, 'FW': 0, 'FY': 0, 'FV': 0},
    repulsions={'C': 5.0, 'D': 5.0, 'S': 5.0, 'Q': 5.0, 'K': 5.0, 'I': 5.0, 'P': 5.0, 'T': 5.0, 'F': 5.0, 'N': 5.0, 'G': 5.0, 'H': 5.0, 'L': 5.0, 'R': 5.0, 'W': 5.0, 'A': 5.0, 'V': 5.0, 'E': 5.0, 'Y': 5.0, 'M': 5.0, 'FC': 1.5, 'FD': 1.5, 'FS': 1.5, 'FQ': 1.5, 'FK': 1.5, 'FI': 1.5, 'FP': 1.5, 'FT': 1.5, 'FF': 1.5, 'FN': 1.5, 'FG': 1.5, 'FH': 1.5, 'FL': 1.5, 'FR': 1.5, 'FW': 1.5, 'FA': 1.5, 'FV': 1.5, 'FE': 1.5, 'FY': 1.5, 'FM': 1.5},
    alpha=0.15,
    hydrophobic_strength=6.5,
    electrostatic_pairs=False,
    electrostatic_interactions={'RR': {'C6': 5, 'C12': 5}, 'RK': {'C6': 5, 'C12': 5}, 'RD': {'C6': 5, 'C12': 5}, 'RE': {'C6': 5, 'C12': 5}, 'RFR': {'C6': 5, 'C12': 5}, 'RFK': {'C6': 5, 'C12': 5}, 'RFD': {'C6': 5, 'C12': 5}, 'RFE': {'C6': 5, 'C12': 5}, 'KK': {'C6': 5, 'C12': 5}, 'KD': {'C6': 5, 'C12': 5}, 'KE': {'C6': 5, 'C12': 5}, 'KFR': {'C6': 5, 'C12': 5}, 'KFK': {'C6': 5, 'C12': 5}, 'KFD': {'C6': 5, 'C12': 5}, 'KFE': {'C6': 5, 'C12': 5}, 'DD': {'C6': 5, 'C12': 5}, 'DE': {'C6': 5, 'C12': 5}, 'DFR': {'C6': 5, 'C12': 5}, 'DFK': {'C6': 5, 'C12': 5}, 'DFD': {'C6': 5, 'C12': 5}, 'DFE': {'C6': 5, 'C12': 5}, 'EE': {'C6': 5, 'C12': 5}, 'EFR': {'C6': 5, 'C12': 5}, 'EFK': {'C6': 5, 'C12': 5}, 'EFD': {'C6': 5, 'C12': 5}, 'EFE': {'C6': 5, 'C12': 5}, 'FRFR': {'C6': 5, 'C12': 5}, 'FRFK': {'C6': 5, 'C12': 5}, 'FRFD': {'C6': 5, 'C12': 5}, 'FRFE': {'C6': 5, 'C12': 5}, 'FKFK': {'C6': 5, 'C12': 5}, 'FKFD': {'C6': 5, 'C12': 5}, 'FKFE': {'C6': 5, 'C12': 5}, 'FDFD': {'C6': 5, 'C12': 5}, 'FDFE': {'C6': 5, 'C12': 5}, 'FEFE': {'C6': 5, 'C12': 5}},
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

