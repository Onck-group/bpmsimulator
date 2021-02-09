# -*- coding: utf-8 -*-
"""
Factory methods for generating 3SPN nucleic acid descriptions from different sources.

:Authors:
    Mark Driver <mdd31>
"""

import logging

import bpmsimulator.generators.coordinategenerator as coordgen
from bpmsimulator.generators.bondmapgenerator import generate_threespn_na_bondmap
from bpmsimulator.classes.molecule.threespnnucleicacid import ThreeSPNNucleicAcid
from bpmsimulator.classes.monomer.threespnmonomer import ThreespnMonomer
import bpmsimulator.io.nucleicacidreader as nucreader

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def generate_nucleic_acid_from_file(filename, potentials,
                                         position_generator=coordgen.generate_nucleic_acid_bead_chain,
                                         monomer_index_start=0, bead_index_start=0):
    ""
    name, base_list = nucreader.read_base_residue_file(filename)
    return generate_nucleic_acid_from_base_list(name, base_list, potentials,
                                         position_generator,
                                         monomer_index_start=monomer_index_start,
                                         bead_index_start=bead_index_start)
    

def generate_nucleic_acid_from_base_list(name, base_list, potentials,
                                         position_generator,
                                         monomer_index_start=0, bead_index_start=0):
    ""
    positions = position_generator(len(base_list))
    monomers = create_monomers(base_list, positions, monomer_index_start=monomer_index_start,
                               bead_index_start=bead_index_start)
    bondmap = generate_threespn_na_bondmap(len(monomers),index_start=bead_index_start)
    return ThreeSPNNucleicAcid(name, monomers=monomers,bondmap=bondmap,
                               potentials=potentials,)
    


def create_monomers(base_list, positions,monomer_index_start=0, bead_index_start=0):
    ""
    monomers = {}
    
    for index, base_type in enumerate(base_list):
        monomer_id =monomer_index_start +index
        bead_id_start = bead_index_start +3*index
        position_array = positions[index]
        monomer = ThreespnMonomer.from_position_array(base_type, position_array, monomer_id,bead_start_index=bead_id_start)
        monomers[monomer.monomer_id] = monomer
    return monomers