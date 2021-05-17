# -*- coding: utf-8 -*-
"""
Factory methods for generating 1BPA protein descriptions from different sources.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.io.proteinreader as proteinreader
import bpmsimulator.generators.coordinategenerator as coordgen
from bpmsimulator.generators.bondmapgenerator import generate_onebpa_protein_bondmap
from bpmsimulator.classes.molecule.onebpaprotein import OnebpaProtein
from bpmsimulator.classes.molecule.onebpacationpiprotein import OneBPACationPiProtein
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import OnebpaNonbondedPotential
from bpmsimulator.classes.potential.onebpa.onebpanonbondedcationpipotential import OnebpaNonbondedCationPiPotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)


DEFAULT_POTENTIALS_FOR_GROM = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "NONBONDED": OnebpaNonbondedPotential(150.0, 300.0),
                             }

DEFAULT_POTENTIALS_FOR_GROM_CATIONPI = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "NONBONDED": OnebpaNonbondedCationPiPotential(150.0, 300.0),
                             }


def generate_protein_from_cg_pdb():
    ""

def generate_protein_from_all_atom_pdb():
    ""




def generate_protein_from_residue_list_file(filename, potentials, 
                                            position_generator=coordgen.generate_bead_coil,
                                            index_start=0, protein_type="1BPA"):
    ""
    LOGGER.debug(f"protein_type: {protein_type}")
    name, residue_list = proteinreader.read_residue_list_file(filename)
    if protein_type == "1BPA":
        return generate_protein_from_residue_list(name, residue_list, potentials,
                                                  position_generator,
                                                  index_start=index_start)
    elif protein_type == "1BPAcatpi":
        LOGGER.debug("Creating 1BPAcatpi molecule")
        return generate_cationpi_protein_from_residue_list(name, residue_list, potentials,
                                                           position_generator,
                                                           index_start=index_start)

def generate_cationpi_protein_from_residue_list(name, residue_list, potentials, 
                                                position_generator,  index_start=0):
    ""
    coordinates = position_generator(len(residue_list))
    monomers = create_monomers(residue_list, coordinates,index_start=index_start)
    bondmap = generate_onebpa_protein_bondmap(len(monomers),index_start=index_start)
    return OneBPACationPiProtein(name, monomers, bondmap, potentials=potentials)


def generate_protein_from_residue_list(name, residue_list, potentials, 
                                       position_generator,  index_start=0):
    ""
    coordinates = position_generator(len(residue_list))
    monomers = create_monomers(residue_list, coordinates,index_start=index_start)
    bondmap = generate_onebpa_protein_bondmap(len(monomers),index_start=index_start)
    return OnebpaProtein(name, monomers, bondmap, potentials=potentials)
    
def create_monomers(residue_list, positions,index_start=0):
    ""
    monomers = {}
    
    for index, residue in enumerate(residue_list, start=index_start):
        monomer = OnebpaMonomer(residue, positions[index], index, index+1)
        monomers[monomer.monomer_id] = monomer
    return monomers


    



