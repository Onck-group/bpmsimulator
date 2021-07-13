# -*- coding: utf-8 -*-
"""
1BPA protein system assembler for running calculations on a single protein.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.generators.nucleicacidgenerator as nucleicacidgenerator
from bpmsimulator.generators.nucleicacidgenerator import generate_nucleic_acid_from_json_block
from bpmsimulator.generators.nucleicacidgenerator import DEFAULT_POTENTIALS_FOR_GROM_3BPN, DEFAULT_POTENTIALS_FOR_GROM_3SPN
from  bpmsimulator.classes.system.singlemoleculesystem import SingleMoleculeSystem
import bpmsimulator.generators.coordinategenerator as coordgen
import bpmsimulator.io.biomoleculewriter as biowriter




logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)



def assemble_openmm_nucleic_acid(filename, potentials, **kwargs):
    
    cgna_type = kwargs.pop("cgna_type", "3BPN")
    nucleic_acid = nucleicacidgenerator.generate_nucleic_acid_from_file(filename, potentials,
                                                                        cgna_type=cgna_type,
                                                                        position_generator=get_coordgen_method(**kwargs))
    system = SingleMoleculeSystem(nucleic_acid,pbc_type=kwargs.get("pbc_type","cubic"))
    pdb_filename = system.create_system_pdb_file()
    return pdb_filename, system


def assemble_gromacs_nucleic_acid(filename, potentials, **kwargs):
    ""
    
    cgna_type = kwargs.pop("cgna_type", "3BPN")
    nucleic_acid = nucleicacidgenerator.generate_nucleic_acid_from_file(filename, potentials,
                                                                        cgna_type=cgna_type,
                                                                        position_generator=get_coordgen_method(**kwargs))
    
    system = SingleMoleculeSystem(nucleic_acid, pbc_type=kwargs.get("pbc_type","cubic"), mdp_files=kwargs.get("mdpfiles"))
    
    gromacs_files = system.get_gromacs_simulation_data(kwargs.pop("nonbonded_filename", 
                                                                  "nonbondedtable.xvg"),
                                                       **kwargs)
    
    system_information_files = system.get_filename_data(**kwargs)
    return {**gromacs_files,
            'system': system,
            'system_inf_files':system_information_files,
            }

def get_coordgen_method(**kwargs):
    ""
    coordgen_type = kwargs.get("coordgen", "helix")
    if coordgen_type == "ladder":
        return coordgen.generate_nucleic_acid_bead_chain
    elif coordgen_type == "box":
        return coordgen.generate_nucleic_acid_bead_box
    else:
        return coordgen.generate_nucleic_acid_bead_helix