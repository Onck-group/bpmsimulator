# -*- coding: utf-8 -*-
"""
Factory methods for generating bond maps for different polymers.

:Authors:
    Mark Driver <mdd31>
"""

import logging
from bpmsimulator.classes.bond.bondmap import BondMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

def generate_onebpa_protein_bondmap(number_of_residues, index_start=0):
    ""
    bondmap = BondMap()
    for index in range(index_start, index_start + number_of_residues-1):
        bondmap.add_bond(index, index+1)
    return bondmap