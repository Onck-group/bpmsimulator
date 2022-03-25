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
from bpmsimulator.classes.molecule.threebpnnucleicacid import ThreeBPNNucleicAcid
from bpmsimulator.classes.monomer.threebpnmonomer import ThreebpnMonomer
import bpmsimulator.io.nucleicacidreader as nucreader
from bpmsimulator.classes.potential.threespn.threespnbondedpotential import ThreeSPNBondedPotential
from bpmsimulator.classes.potential.threespn.threespnanglepotential import ThreeSPNAngulePotential
from bpmsimulator.classes.potential.threespn.threespndihedralpotential import ThreeSPNDihedralPotential
from bpmsimulator.classes.potential.threebpn.threebpnbondedpotential import ThreebpnBondedPotential
from bpmsimulator.classes.potential.threebpn.threebpnanglepotential import ThreeBPNAnglePotential
from bpmsimulator.classes.potential.threebpn.threebpnnonbondedpotential import ThreebpnNonbondedPotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

def create_potentials(**kwargs):
    ""
    potentials = {"3BPNBONDING":ThreebpnBondedPotential(),
                  "3BPNANGULAR":ThreeBPNAnglePotential(),
                  }
    nonbonded_potential = ThreebpnNonbondedPotential(
        kwargs.get("ion_concentration",150), 
                                                                kwargs.get("temperature",300),
                                                                hydrophobicities=kwargs.get("hydrophobicities"),
                                                               charges=kwargs.get("charges"),
                                                               repulsions=kwargs.get("repulsions"),
                 alpha=kwargs.get("alpha"), hydrophobic_strength=kwargs.get("hydrophobic_strength"),
                 electrostatic_pairs=kwargs.get("electrostatic_pairs", False),
                 electrostatic_interactions=kwargs.get("electrostatic_interactions"),
                 nonbonded_pairs=kwargs.get("nonbonded_pairs",False),
                 nonbonded_interactions=kwargs.get("nonbonded_interactions")
        )
    potentials.update({"NONBONDED":nonbonded_potential})
    return potentials

DEFAULT_POTENTIALS_FOR_GROM_3SPN = {"BONDING":ThreeSPNBondedPotential(),
                                    "ANGULAR":ThreeSPNAngulePotential(),
                                    "DIHEDRAL":ThreeSPNDihedralPotential(),
                                    }
DEFAULT_POTENTIALS_FOR_GROM_3BPN = create_potentials()

def generate_nucleic_acid_from_json_block(molecule_json, potentials, cgna_type="3BPN",
                                         position_generator=coordgen.generate_nucleic_acid_bead_helix,
                                         monomer_index_start=0, bead_index_start=0,
                                         **kwargs):
    ""
    name = molecule_json["mol_name"]
    base_list = molecule_json["sequence"]
    return generate_nucleic_acid_from_base_list(name, base_list, potentials,
                                         position_generator,
                                         cgna_type,
                                         monomer_index_start=monomer_index_start,
                                         bead_index_start=bead_index_start)

def generate_nucleic_acid_from_file(filename, potentials, cgna_type="3BPN",
                                         position_generator=coordgen.generate_nucleic_acid_bead_helix,
                                         monomer_index_start=0, bead_index_start=0):
    ""
    name, base_list = nucreader.read_base_residue_file(filename)
    return generate_nucleic_acid_from_base_list(name, base_list, potentials,
                                         position_generator,
                                         cgna_type,
                                         monomer_index_start=monomer_index_start,
                                         bead_index_start=bead_index_start)
    

def generate_nucleic_acid_from_base_list(name, base_list, potentials,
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