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


def create_constraint_map(bead_list, max_distance=np.inf, min_adjacency=3):
    constraint_map = ConstraintMap()

    id_to_local = {b.id: k for k, b in enumerate(bead_list)}

    # Add all constraints within max_distance
    for i, bead1 in enumerate(bead_list):
        for j in range(i + 1, len(bead_list)):
            constraint_map.add_constraint(bead1, bead_list[j], max_distance=max_distance)

    # Fix minimum adjacency
    for node_id in list(constraint_map.constraintmap.nodes):
        # node_id is a bead ID (label), not a local index
        if len(constraint_map.constraintmap[node_id]) < min_adjacency:
            this_bead = bead_list[id_to_local[node_id]]

            adjacent_ids = list(constraint_map.constraintmap[node_id].keys())
            adjacent_beads = [bead_list[id_to_local[aid]] for aid in adjacent_ids]

            other_beads = [
                b for b in bead_list
                if (b not in adjacent_beads) and (b.id != node_id)
            ]

            bead_distance_array = np.zeros((len(other_beads), 2))
            for i, b in enumerate(other_beads):
                bead_distance_array[i, 0] = id_to_local[b.id]  # local index
                distance, dist_unit = this_bead.distance(b)
                bead_distance_array[i, 1] = distance * dist_unit.conversion_factor_to(Unit.nanometer)

            bead_distance_array = bead_distance_array[bead_distance_array[:, 1].argsort()]

            needed = min_adjacency - len(constraint_map.constraintmap[node_id])
            for i in range(needed):
                constraint_map.add_constraint(this_bead, bead_list[int(bead_distance_array[i, 0])])

    return constraint_map

