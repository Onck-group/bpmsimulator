# -*- coding: utf-8 -*-
"""
1BPS glycosamin system assembler for running calculations on a single glycosaminoglycan.

:Authors:
    Saber Shakibi <sbr-shakib>
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.generators.glycosamingenerator as glycosamingenerator 
from bpmsimulator.generators.glycosamingenerator import DEFAULT_POTENTIALS_FOR_GROM_1BPS
from  bpmsimulator.classes.system.singlemoleculesystem import SingleMoleculeSystem
import bpmsimulator.io.biomoleculewriter as biowriter




logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)



def assemble_openmm_glycosamin(filename, potentials, **kwargs):
    
    cgna_type = kwargs.pop("cgna_type", "1BPS")
    glycosamin = nucleicacidgenerator.generate_glycosamin_from_file(filename, potentials,
                                                                        cgna_type=cgna_type)
    system = SingleMoleculeSystem(glycosamin,pbc_type=kwargs.get("pbc_type","cubic"))
    pdb_filename = system.create_system_pdb_file()
    return pdb_filename, system


def assemble_gromacs_glycosamin(filename, potentials, **kwargs):
    ""
    
    cgna_type = kwargs.pop("cgna_type", "1BPS")
    glycosamin = glycosamingenerator.generate_glycosamin_from_file(filename, potentials,
                                                                        cgna_type=cgna_type)
    
    system = SingleMoleculeSystem(glycosamin, pbc_type=kwargs.get("pbc_type","cubic"), mdp_files=kwargs.get("mdpfiles"))
    
    gromacs_files = system.get_gromacs_simulation_data(kwargs.pop("nonbonded_filename", 
                                                                  "nonbondedtable.xvg"),
                                                       **kwargs)
    
    system_information_files = system.get_filename_data(**kwargs)
    return {**gromacs_files,
            'system': system,
            'system_inf_files':system_information_files,
            }