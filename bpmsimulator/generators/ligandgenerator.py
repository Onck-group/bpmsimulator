# -*- coding: utf-8 -*-
"""
Factory methods for generating Ligand molecules.

:Authors:
    Mark Driver <mdd31>
"""

import logging
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.molecule.domain.labeldomain import LabelDomain
from bpmsimulator.classes.molecule.ligand import Ligand
from bpmsimulator.information.threebpndata import BEAD_MASSES
from bpmsimulator.information.threebpndata import BEAD_CHARGES
from bpmsimulator.information.threebpndata import BEAD_DIAMETERS
from bpmsimulator.information.threebpndata import NA_1BPA_HYDROPHOBICITIES
from bpmsimulator.information import labeldata
from openmm import unit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

def generate_ligand_from_json_block(molecule_json,
                                    potentials,
                                    index_start=0,
                                    **kwargs,):
    ""
    if molecule_json["mol_name"] == "NADH":
        return generate_nadh_ligand(potentials, index_start=index_start)
    if molecule_json["mol_name"] == "ALEXA":
        return generate_alexa_ligand(potentials, index_start=index_start)
    
    


def generate_nadh_ligand(potentials,index_start=0):
    ""
    position_array_NADH = {
        "NA": [-4.425, -0.800, 0.625],
        "NR1": [-0.371, -2.573, -1.338],
        "NP1": [3.900, -2.231, 0.718],
        "NP2": [3.847, 0.054, 2.483],
        "NR2": [-0.297, 2.593, 1.577],
        "NN": [1.569, 1.990, -2.637]
        };
    
    beads = {
        0: Particle("NP", bead_id=0,
                    position=position_array_NADH["NP1"], mass=BEAD_MASSES["NP"],
                    charge=BEAD_CHARGES["NP"],diameter=BEAD_DIAMETERS["NP"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NP"],unit=unit.nanometer),
        1: Particle("NR", bead_id=1,
                    position=position_array_NADH["NR1"], mass=BEAD_MASSES["NR"],
                    charge=BEAD_CHARGES["NR"],diameter=BEAD_DIAMETERS["NR"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NR"],unit=unit.nanometer),
        2: Particle("NA", bead_id=2,
                    position=position_array_NADH["NA"], mass=BEAD_MASSES["NA"],
                    charge=BEAD_CHARGES["NA"],diameter=BEAD_DIAMETERS["NA"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NA"],unit=unit.nanometer),
        3: Particle("NP", bead_id=3,
                    position=position_array_NADH["NP2"], mass=BEAD_MASSES["NP"],
                    charge=BEAD_CHARGES["NP"],diameter=BEAD_DIAMETERS["NP"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NP"],unit=unit.nanometer),
        4: Particle("NR", bead_id=4,
                    position=position_array_NADH["NR2"], mass=BEAD_MASSES["NR"],
                    charge=BEAD_CHARGES["NR"],diameter=BEAD_DIAMETERS["NR"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NR"],unit=unit.nanometer),
        5: Particle("NN", bead_id=5,
                    position=position_array_NADH["NN"], mass=BEAD_MASSES["NN"],
                    charge=BEAD_CHARGES["NN"],diameter=BEAD_DIAMETERS["NN"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NN"],unit=unit.nanometer)    
    };
    
    domainbondmap = DomainBondMap(adjecency_rep={0:{1:{}, 3:{},}, 1:{2:{}}, 2:{},
                                                 3:{4:{}}, 4:{5:{}}, 5:{}});
    
    bondmap = BondMap(domainmaps={"NADH":domainbondmap}, domain_connections={},
                      ignore_dihedrals=["NADH"],
                      stacking_interactions=[(2,5)])
    
    return Ligand("NADH", beads=beads,
                  bondmap=bondmap,
                  potentials=potentials,
                  bead_type="3BPN",
                  ligand_type="NDH"
                  )

def generate_alexa_ligand(potentials,index_start=0):
    ""
    position_array_ALEXA = {
        "S1": [6.429, 1.404, 0.830],
        "F": [3.011, 0.044, -0.260],
        "A": [-1.955, 1.173, -0.366],
        "M": [-6.145, -0.596, 0.521],
        "S2": [5.648, -2.815, -0.102],
        }
    
    beads = {
        0: Particle("DS", bead_id=0,
                    position=position_array_ALEXA["S1"], mass=labeldata.BEAD_MASSES["DS"],
                    charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
        1: Particle("DS", bead_id=1,
                    position=position_array_ALEXA["S2"], mass=labeldata.BEAD_MASSES["DS"],
                    charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
        2: Particle("DF", bead_id=2,
                    position=position_array_ALEXA["F"], mass=labeldata.BEAD_MASSES["DF"],
                    charge=labeldata.BEAD_CHARGES["DF"],diameter=labeldata.BEAD_DIAMETERS["DF"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DF"],unit=unit.nanometer),
        3: Particle("DA", bead_id=3,
                    position=position_array_ALEXA["A"], mass=labeldata.BEAD_MASSES["DA"],
                    charge=labeldata.BEAD_CHARGES["DA"],diameter=labeldata.BEAD_DIAMETERS["DA"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DA"],unit=unit.nanometer),
        4: Particle("DM", bead_id=4,
                    position=position_array_ALEXA["M"], mass=labeldata.BEAD_MASSES["DM"],
                    charge=labeldata.BEAD_CHARGES["DM"],diameter=labeldata.BEAD_DIAMETERS["DM"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DM"],unit=unit.nanometer),
        
    }
    domainbondmap = DomainBondMap(adjecency_rep={0:{1:{}, 2:{}},
                                                      1:{ 2:{},},
                                                      2:{3:{}},
                                                 3:{4:{}}})
        
    bondmap = BondMap(domainmaps={"ALEXA":domainbondmap}, domain_connections={},
                      ignore_dihedrals=["ALEXA"],
                      )
    
    return Ligand("ALEXA", beads=beads,
                  bondmap=bondmap,
                  potentials=potentials,
                  bead_type="LABEL",
                  ligand_type="ALX"
                  )

def generate_label_domain(label_name, potentials, index_start=0):
    ""
    if label_name == "ALEXA":
        return generate_alexa_domain(potentials, index_start=index_start)

def generate_alexa_domain(potentials, index_start=0):
    ""
    position_array_ALEXA = {
        "S1": [6.429, 1.404, 0.830],
        "F": [3.011, 0.044, -0.260],
        "A": [-1.955, 1.173, -0.366],
        "M": [-6.145, -0.596, 0.521],
        "S2": [5.648, -2.815, -0.102],
        }
    
    beads = {
        0: Particle("DS", bead_id=0,
                    position=position_array_ALEXA["S1"], mass=labeldata.BEAD_MASSES["DS"],
                    charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
        1: Particle("DS", bead_id=1,
                    position=position_array_ALEXA["S2"], mass=labeldata.BEAD_MASSES["DS"],
                    charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
        2: Particle("DF", bead_id=2,
                    position=position_array_ALEXA["F"], mass=labeldata.BEAD_MASSES["DF"],
                    charge=labeldata.BEAD_CHARGES["DF"],diameter=labeldata.BEAD_DIAMETERS["DF"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DF"],unit=unit.nanometer),
        3: Particle("DA", bead_id=3,
                    position=position_array_ALEXA["A"], mass=labeldata.BEAD_MASSES["DA"],
                    charge=labeldata.BEAD_CHARGES["DA"],diameter=labeldata.BEAD_DIAMETERS["DA"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DA"],unit=unit.nanometer),
        4: Particle("DM", bead_id=4,
                    position=position_array_ALEXA["M"], mass=labeldata.BEAD_MASSES["DM"],
                    charge=labeldata.BEAD_CHARGES["DM"],diameter=labeldata.BEAD_DIAMETERS["DM"],
                    element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DM"],unit=unit.nanometer),
        
    }
    domainbondmap = DomainBondMap(adjecency_rep={0:{1:{}, 2:{}},
                                                      1:{ 2:{},},
                                                      2:{3:{}},
                                                 3:{4:{}}})
    
    return LabelDomain("ALEXA",
                       beads=beads,
                       bondmap=domainbondmap,
                       potentials=potentials,
                       label_type="ALX")