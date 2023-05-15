# -*- coding: utf-8 -*-
"""
Factory methods for generating constraint maps for different folded polymers.

:Authors:
    Mark Driver <mdd31>
    Saber Shakibi <sbr-shakibi>
"""

import numpy as np
import logging
from bpmsimulator.classes.bond.constraintmap import ConstraintMap
from openmm import unit as Unit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_constraint_map(bead_list,max_distance=np.inf,min_adjacency=3):
    """"""
    constraint_map = ConstraintMap()

    for i, bead1 in enumerate(bead_list):

        for j in range(i + 1, len(bead_list)):
            constraint_map.add_constraint(bead1, bead_list[j],max_distance=max_distance)
    # Checking and fixing the minimum adjacency requirement
    for node in constraint_map.constraintmap.nodes:
        if len(constraint_map.constraintmap[node]) < min_adjacency:
            node_adjacency_no=len(constraint_map.constraintmap[node])
            this_bead=bead_list[node]
            adjacent_beads = [bead_list[f] for f in constraint_map.constraintmap[node].keys()]
            other_beads=[bead for bead in bead_list if (bead not in adjacent_beads and bead.id != node)]
            bead_distance_array=np.zeros((len(other_beads),2))
            for i, bead1 in enumerate(other_beads):
                bead_distance_array[i,0]= bead1.id
                distance, dist_unit = this_bead.distance(other_beads[i])
                bead_distance_array[i,1] = distance * dist_unit.conversion_factor_to(Unit.nanometer)
            # Getting a list of the closest beads to this_bead
            bead_distance_array=bead_distance_array[bead_distance_array[:, 1].argsort()]
            # adding constaints to the close beads to meet the minmum adjacency requirement
            for i in range(0,min_adjacency - len(constraint_map.constraintmap[node])):
                constraint_map.add_constraint(this_bead, bead_list[int(bead_distance_array[i,0])])
    return constraint_map
