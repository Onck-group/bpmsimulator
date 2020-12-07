# -*- coding: utf-8 -*-
"""
Factory methods for generating 1BPA protein descriptions from different sources.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.io.proteinreader as proteinreader
import bpmsimulator.generators.coordinategenerator as coordgen
from bpmsimulator.classes.polymer.onebpaprotein import OnebpaProtein
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.bond.bondmap import BondMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)



def generate_protein_from_cg_pdb():
    ""

def generate_protein_from_all_atom_pdb():
    ""




def generate_protein_from_residue_list_file(filename, potentials, 
                                            position_generator=coordgen.generate_bead_coil,
                                            index_start=0):
    ""
    name, residue_list = proteinreader.read_residue_list_file(filename)
    return generate_protein_from_residue_list(name, residue_list, potentials,
                                              position_generator,
                                              index_start=index_start)


def generate_protein_from_residue_list(name, residue_list, potentials, 
                                       position_generator,  index_start=0):
    ""
    coordinates = position_generator(len(residue_list))
    monomers = create_monomers(residue_list, coordinates,index_start=index_start)
    bondmap = generate_bondmap(len(monomers),index_start=index_start)
    return OnebpaProtein(name, monomers, bondmap, potentials=potentials)
    
def create_monomers(residue_list, positions,index_start=0):
    ""
    monomers = {}
    
    for index, residue in enumerate(residue_list, start=index_start):
        monomer = OnebpaMonomer(residue, positions[index], index, index+1)
        monomers[monomer.monomer_id] = monomer
    return monomers

def generate_bondmap(number_of_residues, index_start=0):
    ""
    bondmap = BondMap()
    for index in range(index_start, index_start + number_of_residues-1):
        bondmap.add_bond(index, index+1)
    return bondmap
    



