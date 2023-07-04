# -*- coding: utf-8 -*-
"""
Factory methods for generating bond maps for different polymers.

:Authors:
    Mark Driver <mdd31>
"""

import logging
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def generate_threespn_na_bondmap(
    number_of_nucleotides, index_start=0, phosphate_start=True
):
    """"""
    bondmap = DomainBondMap()

    if not phosphate_start:
        bondmap.add_bond(index_start, index_start + 1)
        if index_start + 3 < index_start - 2 + 3 * number_of_nucleotides:
            bondmap.add_bond(index_start, index_start + 2)
        for index in range(
            index_start + 2, index_start - 1 + 3 * number_of_nucleotides, 3
        ):
            bondmap.add_bond(index, index + 1)
            bondmap.add_bond(index + 1, index + 2)
            if index + 3 < index_start - 2 + 3 * number_of_nucleotides:
                bondmap.add_bond(index + 1, index + 3)
        return bondmap
    else:
        for index in range(index_start, index_start - 1 + 3 * number_of_nucleotides, 3):
            bondmap.add_bond(index, index + 1)
            bondmap.add_bond(index + 1, index + 2)
            if index + 3 < index_start - 1 + 3 * number_of_nucleotides:
                bondmap.add_bond(index + 1, index + 3)
        return bondmap


def generate_onebpa_protein_bondmap(number_of_residues, index_start=0):
    """Generate 1BPA protein type bond map.

    Parameters
    ----------
    number_of_residues : int
        Number of residues in protein.
    index_start : int, optional
        Bead index to start from. The default is 0.

    Returns
    -------
    bondmap : BondMap
        BondMap.

    """
    bondmap = DomainBondMap()
    for index in range(index_start, index_start + number_of_residues - 1):
        bondmap.add_bond(index, index + 1)
    return bondmap

def generate_1bps_bondmap(number_of_monoascchs, index_start=0,GCU_start=True):
    """Generate 1BPS Polysaccharide type bond map.

    Parameters
    ----------
    number_of_monosacchs : int
        Number of monosaccharides in the protein.
    index_start : int, optional
        Bead index to start from. The default is 0.

    Returns
    -------
    bondmap : BondMap
        BondMap.

    """
    
    bondmap = DomainBondMap()
    # Bondmap without GGX and GGXG potentials
    for index in range(index_start, index_start + 2*number_of_monoascchs - 2,2):
        bondmap.add_bond(index, index + 2) # steps of two is used to give room for virtual sites
    # Adding XGG angles
    if GCU_start:
        for i in range(index_start,index_start + 2*number_of_monoascchs - 8,4):
            bondmap.angular_trios.append([i+2, i+4, i+8])
    else:
        for i in range(index_start,index_start + 2*number_of_monoascchs - 6,4):
            bondmap.angular_trios.append([i  , i+2, i+6])
    # Adding GXGG dihedrals
    if GCU_start:
        for i in range(index_start,index_start + 2*number_of_monoascchs - 10,4):
            bondmap.dihedral_quartets.append([i  , i+2, i+4, i+8])
    else:
        for i in range(index_start,index_start + 2*number_of_monoascchs - 8,4):
            bondmap.dihedral_quartets.append([i+2, i+4, i+6, i+10])
    return bondmap
    
