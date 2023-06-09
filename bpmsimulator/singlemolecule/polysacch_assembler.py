# -*- coding: utf-8 -*-
"""
1BPS polysaccharide system assembler for running calculations on a single polysaccharide.

:Authors:
    Saber Shakibi <sbr-shakib>
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.generators.polysacch_generator as polysacch_generator 
from bpmsimulator.generators.polysacch_generator import DEFAULT_POTENTIALS_FOR_GROM_1BPS
from  bpmsimulator.classes.system.singlemoleculesystem import SingleMoleculeSystem
import bpmsimulator.io.biomoleculewriter as biowriter




logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def assemble_gromacs_polysacch(filename, potentials, **kwargs):
    ""
    
    cgna_type = kwargs.pop("cgna_type", "1BPS")
    polysacch = polysacch_generator.generate_polysacch_from_file(filename, potentials,
                                                                        cgna_type=cgna_type)
    
    system = SingleMoleculeSystem(polysacch, pbc_type=kwargs.get("pbc_type","cubic"), mdp_files=kwargs.get("mdpfiles"))
    
    gromacs_files = system.get_gromacs_simulation_data(kwargs.pop("nonbonded_filename", 
                                                                  "nonbondedtable.xvg"),
                                                       **kwargs)
    
    system_information_files = system.get_filename_data(**kwargs)
    return {**gromacs_files,
            'system': system,
            'system_inf_files':system_information_files,
            }