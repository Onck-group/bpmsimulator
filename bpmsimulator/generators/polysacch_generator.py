# -*- coding: utf-8 -*-
"""
Factory methods for generating 1BPS plysaccharide descriptions from different sources.

:Authors:
    Saber shakibi <sbr-shakibi>
    Mark Driver <mdd31>
"""

import logging

import numpy as np
import bpmsimulator.generators.coordinategenerator as coordgen
from bpmsimulator.generators.bondmapgenerator import generate_1bps_bondmap
#import bpmsimulator.io.polysacch_reader as ps_reader
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.information import onebps_data
from bpmsimulator.classes.bead.virtualsite import VirtualSite
from bpmsimulator.classes.monomer.onebpsmonomer import OnebpsMonosacch
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential)
from bpmsimulator.classes.potential.onebps.onebps_angle_potential import (
    OneBPSAnglePotential)
from bpmsimulator.classes.potential.onebps.onebps_dihedral_potential import ( 
    OneBPSDihedralPotential)
from bpmsimulator.classes.potential.onebps.onebps_bonded_potential import (
    OneBPSBondedPotential)
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import (
    OnebpaNonbondedPotential)
from bpmsimulator.classes.molecule.onebps_polysacch import Onebps_polysacch
import pdb


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


DEFAULT_POTENTIALS_FOR_GROM_1BPS = {"BONDING":OneBPSBondedPotential(),
                                    "ANGULAR":OneBPSAnglePotential(),
                                    "DIHEDRAL":OneBPSDihedralPotential(),
                                    "NONBONDED":OnebpaNonbondedPotential(ion_concentration=150,temperature=300)
                                    }

def create_potentials(**kwargs):
    """"""
    potentials = {
        "1BPSBONDING": UniformHarmonicBondPotential(onebps_data.K_b, onebps_data.bl),
        "1BPSANGULAR": OnebpaAnglePotential(),
        "1BPSDIHEDRAL": OnebpaDihedralPotential(),
    }
    nonbonded_potential = OnebpaNonbondedCationPiPotential(
            kwargs.get("ion_concentration", 150),
            kwargs.get("temperature", 300),
            hydrophobicities=kwargs.get("hydrophobicities"),
            charges=kwargs.get("charges"),
            repulsions=kwargs.get("repulsions"),
            alpha=kwargs.get("alpha"),
            hydrophobic_strength=kwargs.get("hydrophobic_strength"),
            electrostatic_pairs=kwargs.get("electrostatic_pairs", False),
            electrostatic_interactions=kwargs.get("electrostatic_interactions"),
            nonbonded_pairs=kwargs.get("nonbonded_pairs", False),
            nonbonded_interactions=kwargs.get("nonbonded_interactions"),
            catpi=kwargs.get("catpi"),
            r_catpi=kwargs.get("r_catpi"),
        )
    potentials.update({"NONBONDED": nonbonded_potential})
    return potentials


# def generate_protein_from_json_block(
#     molecule_json,
#     potentials,
#     position_generator=coordgen.generate_bead_coil,
#     index_start=0,
#     **kwargs):
#     """

#     Parameters
#     ----------
#     molecule_json : TYPE
#         DESCRIPTION.
#     potentials : TYPE
#         DESCRIPTION.
#     position_generator : TYPE, optional
#         DESCRIPTION. The default is coordgen.generate_bead_coil.
#     index_start : TYPE, optional
#         DESCRIPTION. The default is 0.
#     protein_type : TYPE, optional
#         DESCRIPTION. The default is "1BPA".

#     Returns
#     -------
#     TYPE
#         DESCRIPTION.

#     """
#     # add logic here when extending JSON functionality to determine how to generate protein.
#     name = molecule_json["mol_name"]
#     if "sequence" in molecule_json.keys():
#         residue_list = molecule_json["sequence"]
#         LOGGER.info(f"protein type: {protein_type}")
#         return generate_protein_from_residue_information(
#             name,
#             residue_list,
#             potentials,
#             position_generator=position_generator,
#             index_start=index_start,
#             protein_type=protein_type,
#         )




def generate_polysacch_from_length_and_type(
        name, N_monosacchs,poly_sacch_type,
        potentials=DEFAULT_POTENTIALS_FOR_GROM_1BPS,**kwargs):
    
    if N_monosacchs % 2 ==1:
        raise ValueError("Only even number of monosaccharides are supported!")
    
    if poly_sacch_type=='HA':
        sacch_list='GN'*int(N_monosacchs/2)
    elif poly_sacch_type=='C4S':
        sacch_list='GA'*int(N_monosacchs/2)
    elif poly_sacch_type=='C6S':
        sacch_list='GS'*int(N_monosacchs/2) # This assumes an even number of monosaccharides
    N_beads=2*N_monosacchs-1 # Two beads (one real + one virtual) per monosaccharide - one virtual bead in the start of the chain
    helix_axis=kwargs.pop("side_chain_axis",[0,0,1])
    bead_0_loc=kwargs.pop("side_chain_start_pos",[0,0,0])    
    coordinates=coordgen.generate_generic_bead_helix(N_beads,
                                                     axis_vector=helix_axis,
                                                     bead_0_loc=bead_0_loc)

    monomer_index_start=kwargs.pop("monomer_index_start",0)
    bead_index_start=kwargs.pop("bead_index_start",0)

    BondMap=generate_1bps_bondmap(N_monosacchs,index_start=bead_index_start)
    monomers=create_monomers(sacch_list, coordinates,
                             monomer_index_start=monomer_index_start,
                             bead_index_start=bead_index_start)
    
    return Onebps_polysacch(name, monomers, bondmap=BondMap, potentials=potentials)


def generate_polysacch_from_monosacch_names(
        name, saccharide_list,
        potentials=DEFAULT_POTENTIALS_FOR_GROM_1BPS,**kwargs):
    
    N_monosacchs = len(saccharide_list)
    sacch_list=saccharide_list
    N_beads=2*N_monosacchs -1 # Two beads (one real + one virtual) per monosaccharide - one virtual bead in the start of the chain
    helix_axis=kwargs.pop("side_chain_axis",[0,0,1])
    bead_0_loc=kwargs.pop("side_chain_start_pos",[0,0,0])    
    coordinates=coordgen.generate_generic_bead_helix(N_beads,
                                                     axis_vector=helix_axis,
                                                     bead_0_loc=bead_0_loc)

    monomer_index_start=kwargs.pop("monomer_index_start",0)
    bead_index_start=kwargs.pop("bead_index_start",0)
    
    if (saccharide_list[0]=="G" or saccharide_list[0]=="Z"):
        GCU_start=True
    else:
        GCU_start=False
    
    BondMap=generate_1bps_bondmap(N_monosacchs,index_start=bead_index_start,GCU_start=GCU_start)
    monomers=create_monomers(sacch_list, coordinates,
                             monomer_index_start=monomer_index_start,
                             bead_index_start=bead_index_start)
    
    return Onebps_polysacch(name, monomers, bondmap=BondMap, potentials=potentials)


def create_monomers(sacch_list, positions, monomer_index_start=0, bead_index_start=0):
    ""
    monomers = {}
    
    
    for index, monosacch_type in enumerate(sacch_list):
        
        monomer_id =monomer_index_start +index
        if index!=0:
            bead_id_start = bead_index_start +2*index -1
            position_array = positions[index:index+2]
        else:
            bead_id_start = bead_index_start
            position_array = positions[index:index+1]
        monomer = None
        monomer = OnebpsMonosacch.from_position_array(
            monosacch_type,position_array,monomer_id,bead_start_index=bead_id_start
            )
        monomers[monomer.monomer_id] = monomer
    return monomers
