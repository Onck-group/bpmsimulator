# -*- coding: utf-8 -*-
"""
Factory methods for generating 1BPS glycosaminoglycan descriptions from different sources.

:Authors:
    Saber shakibi <sbr-shakibi>
    Mark Driver <mdd31>
"""

import logging

import bpmsimulator.generators.coordinategenerator as coordgen
from bpmsimulator.generators.bondmapgenerator import generate_threespn_na_bondmap
from bpmsimulator.classes.molecule.threespnnucleicacid import ThreeSPNNucleicAcid
from bpmsimulator.classes.monomer.threespnmonomer import ThreespnMonomer
from bpmsimulator.classes.molecule.threebpnnucleicacid import ThreeBPNNucleicAcid
from bpmsimulator.classes.monomer.threebpnmonomer import ThreebpnMonomer
import bpmsimulator.io.nucleicacidreader as nucreader
from bpmsimulator.classes.potential.onebps.threespnbondedpotential import ThreeSPNBondedPotential
from bpmsimulator.classes.potential.onebps.threespnanglepotential import ThreeSPNAngulePotential
from bpmsimulator.classes.potential.onebps.threespndihedralpotential import ThreeSPNDihedralPotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

DEFAULT_POTENTIALS_FOR_GROM_1BPS = {"BONDING":UniformHarmonicBondPotential(),
                                    "ANGULAR":ThreeSPNAngulePotential(),
                                    "DIHEDRAL":ThreeSPNDihedralPotential(),
                                    }

def generate_glycosamin_from_file(filename, potentials, cgna_type="3BPN",
                                         position_generator=coordgen.generate_glycosamin_bead_helix,
                                         monomer_index_start=0, bead_index_start=0):
    ""
    name, base_list = nucreader.read_base_residue_file(filename)
    return generate_glycosamin_from_base_list(name, base_list, potentials,
                                         position_generator,
                                         cgna_type,
                                         monomer_index_start=monomer_index_start,
                                         bead_index_start=bead_index_start)
    

def generate_glycosamin_from_base_list(name, base_list, potentials,
                                         position_generator,
                                         cg_type,
                                         monomer_index_start=0, bead_index_start=0):
    ""
    positions = position_generator(len(base_list))
    monomers = create_monomers(base_list, positions, cg_type, monomer_index_start=monomer_index_start,
                               bead_index_start=bead_index_start)
    bondmap = generate_threespn_na_bondmap(len(monomers),index_start=bead_index_start)
    if cg_type == "3BPN":
        return ThreeBPNNucleicAcid(name, monomers=monomers,bondmap=bondmap,
                               potentials=potentials,)
    elif cg_type == "3SPN":
        return ThreeSPNNucleicAcid(name, monomers=monomers,bondmap=bondmap,
                                   potentials=potentials,)
    


def create_monomers(base_list, positions, cg_type, monomer_index_start=0, bead_index_start=0):
    ""
    monomers = {}
    
    for index, base_type in enumerate(base_list):
        monomer_id =monomer_index_start +index
        bead_id_start = bead_index_start +3*index
        position_array = positions[index]
        monomer = None
        if cg_type == "3BPN":
            monomer = ThreebpnMonomer.from_position_array(base_type, position_array, monomer_id,bead_start_index=bead_id_start)
        elif cg_type == "3SPN":
            monomer = ThreespnMonomer.from_position_array(base_type, position_array, monomer_id,bead_start_index=bead_id_start)
        monomers[monomer.monomer_id] = monomer
    return monomers