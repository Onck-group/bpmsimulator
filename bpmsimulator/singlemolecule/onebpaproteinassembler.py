# -*- coding: utf-8 -*-
"""
1BPA protein system assembler for running calculations on a single protein.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.generators.onebpaproteingenerator as onebpagen
from  bpmsimulator.classes.system.singlemoleculesystem import SingleMoleculeSystem
import bpmsimulator.io.biomoleculewriter as biowriter
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.information.gromacsdefaults as gromacsdefaults
import bpmsimulator.io.topcreator as topcreator
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

DEFAULT_POTENTIALS_FOR_GROM = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB": OnebpaCoulombPotential(150.0, 300.0),
                             "DISPERSION":OnebpaDispersionPotential()}

def assemble_openmm_protein(filename, potentials, **kwargs):
    ""
    protein_type =  kwargs.get("protein_type", "1BPA")
    protein = onebpagen.generate_protein_from_residue_list_file(filename, potentials,
                                                                protein_type=protein_type)
    protein_system = SingleMoleculeSystem(protein,pbc_type=kwargs.get("pbc_type","length"))
    pdb_filename = protein_system.create_system_pdb_file()
    return pdb_filename, protein_system
                                                                

def assemble_gromacs_onebpa_protein(filename, potentials, **kwargs):
    ""
    protein_type =  kwargs.get("protein_type", "1BPA")
    protein = onebpagen.generate_protein_from_residue_list_file(filename, potentials,
                                                                protein_type=protein_type)
    system = SingleMoleculeSystem(protein, mdp_files=kwargs.get("mdpfiles"))
    
    gromacs_files = system.get_gromacs_simulation_data(kwargs.pop("nonbonded_filename", "nonbondedtable.xvg"), **kwargs)
    
    protein_information_files = system.get_filename_data(**kwargs)
    return {**gromacs_files,
            'system': system,
            'protein_inf_files':protein_information_files,
            }

