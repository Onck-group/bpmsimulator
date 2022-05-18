# -*- coding: utf-8 -*-
"""
Factory methods for generating constraint maps for different folded polymers.

:Authors:
    Mark Driver <mdd31>
"""

import logging
from bpmsimulator.classes.bond.constraintmap import ConstraintMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_constraint_map(bead_list):
    ""
    constraint_map = ConstraintMap()
    
    for i, bead1 in enumerate(bead_list):
        
        for j in range(i+1,len(bead_list)):
            constraint_map.add_constraint(bead1, bead_list[j])
    return constraint_map

