# -*- coding: utf-8 -*-
"""
1BPA protein system assembler for running calculations on a single protein.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.generators.nucleicacidgenerator as nucleicacidgenerator
from  bpmsimulator.classes.system.singlemoleculesystem import SingleMoleculeSystem
import bpmsimulator.io.biomoleculewriter as biowriter
from bpmsimulator.classes.potential.threespn.threespnbondedpotential import ThreeSPNBondedPotential
from bpmsimulator.classes.potential.threespn.threespnanglepotential import ThreeSPNAngulePotential
from bpmsimulator.classes.potential.threespn.threespndihedralpotential import ThreeSPNDihedralPotential

from bpmsimulator.classes.potential.threebpn.threebpnbondedpotential import ThreebpnBondedPotential
from bpmsimulator.classes.potential.threebpn.threebpnanglepotential import ThreeBPNAnglePotential
from bpmsimulator.classes.potential.threebpn.threebpncoulombpotential import ThreebpnCoulombPotential
from bpmsimulator.classes.potential.threebpn.threebpndispersionpotential import ThreebpnDispersionPotential



logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

DEFAULT_POTENTIALS_FOR_GROM_3SPN = {"BONDING":ThreeSPNBondedPotential(),
                                    "ANGULAR":ThreeSPNAngulePotential(),
                                    "DIHEDRAL":ThreeSPNDihedralPotential(),
                                    }
DEFAULT_POTENTIALS_FOR_GROM_3BPN = {"BONDING":ThreebpnBondedPotential(),
                           "ANGULAR":ThreeBPNAnglePotential(),
                           "COULOMB":ThreebpnCoulombPotential(150, 300),
                           "DISPERSION":ThreebpnDispersionPotential(),
                           }

def assemble_openmm_nucleic_acid(filename, potentials, **kwargs):
    
    cgna_type = kwargs.pop("cgna_type", "3BPN")
    nucleic_acid = nucleicacidgenerator.generate_nucleic_acid_from_file(filename, potentials,
                                                                        cgna_type=cgna_type)
    system = SingleMoleculeSystem(nucleic_acid,pbc_type=kwargs.get("pbc_type","cubic"))
    pdb_filename = system.create_system_pdb_file()
    return pdb_filename, system


def assemble_gromacs_nucleic_acid(filename, potentials, **kwargs):
    ""
    
    cgna_type = kwargs.pop("cgna_type", "3BPN")
    nucleic_acid = nucleicacidgenerator.generate_nucleic_acid_from_file(filename, potentials,
                                                                        cgna_type=cgna_type)
    
    system = SingleMoleculeSystem(nucleic_acid, pbc_type=kwargs.get("pbc_type","cubic"), mdp_files=kwargs.get("mdpfiles"))
    
    gromacs_files = system.get_gromacs_simulation_data(kwargs.pop("nonbonded_filename", 
                                                                  "nonbondedtable.xvg"),
                                                       **kwargs)
    
    system_information_files = system.get_filename_data(**kwargs)
    return {**gromacs_files,
            'system': system,
            'system_inf_files':system_information_files,
            }