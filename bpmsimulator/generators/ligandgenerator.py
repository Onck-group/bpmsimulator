# -*- coding: utf-8 -*-
"""
Factory methods for generating Ligand molecules.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import io
import bpmsimulator.generators.coordinategenerator as coordgen
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.monomer.threebpnmonomer import ThreebpnMonomer
from bpmsimulator.classes.molecule.ligand import Ligand
from bpmsimulator.generators.nucleicacidgenerator import DEFAULT_POTENTIALS_FOR_GROM_3BPN
from bpmsimulator.information.threebpndata import BEAD_MASSES
from bpmsimulator.information.threebpndata import BEAD_CHARGES
from bpmsimulator.information.threebpndata import BEAD_DIAMETERS
from bpmsimulator.information.threebpndata import NA_1BPA_HYDROPHOBICITIES
from openmm import unit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


position_array_NADH = [[-4.425, -0.800, 0.625],
                       [-0.371, -2.573, -1.338],
                       [3.900, -2.231, 0.718],
                       [3.847, 0.054, 2.483],
                       [-0.297, 2.593, 1.577],
                       [1.569, 1.990, -2.637]];

def generate_nadh_ligand(potentials,position_array_NADH,chain_id=None,molecule_id=None):
    ""
    beads = {
        0: Particle("NA", bead_id=0,
                    position=position_array_NADH[0], mass=BEAD_MASSES["NA"],
                    charge=BEAD_CHARGES["NA"],diameter=BEAD_DIAMETERS["NA"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NA"],unit=unit.nanometer),
        1: Particle("NR", bead_id=1,
                    position=position_array_NADH[1], mass=BEAD_MASSES["NR"],
                    charge=BEAD_CHARGES["NR"],diameter=BEAD_DIAMETERS["NR"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NR"],unit=unit.nanometer),
        2: Particle("NP", bead_id=2,
                    position=position_array_NADH[2], mass=BEAD_MASSES["NP"],
                    charge=BEAD_CHARGES["NP"],diameter=BEAD_DIAMETERS["NP"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NP"],unit=unit.nanometer),
        3: Particle("NP", bead_id=3,
                    position=position_array_NADH[3], mass=BEAD_MASSES["NP"],
                    charge=BEAD_CHARGES["NP"],diameter=BEAD_DIAMETERS["NP"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NP"],unit=unit.nanometer),
        4: Particle("NR", bead_id=4,
                    position=position_array_NADH[4], mass=BEAD_MASSES["NR"],
                    charge=BEAD_CHARGES["NR"],diameter=BEAD_DIAMETERS["NR"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NR"],unit=unit.nanometer),
        5: Particle("NN", bead_id=5,
                    position=position_array_NADH[5], mass=BEAD_MASSES["NN"],
                    charge=BEAD_CHARGES["NN"],diameter=BEAD_DIAMETERS["NN"],
                    element=None,hydrophobicity=NA_1BPA_HYDROPHOBICITIES["NN"],unit=unit.nanometer)    
    }
    
    domainbondmap = DomainBondMap()
    
    for index in range(5-1):
        domainbondmap.add_bond(index, index+1) 
    
    return Ligand("NADH", beads=beads,
                  bondmap=domainbondmap,
                  potentials=potentials,
                  chain_id=chain_id,
                  molecule_id=molecule_id,
                  bead_type="3BPN",
                  ligand_type="NDH"
                  )

