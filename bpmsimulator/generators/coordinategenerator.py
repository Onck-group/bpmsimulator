# -*- coding: utf-8 -*-
"""
Script containing methods to generate coordinates.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)




def generate_bead_coil(n_beads):
    """This generates beads in a helical coil shape.
    
    Optional method to generate positions when coordinates are not known.
    Does not produce optimised structures- designed to replicate method used
    in previous iteraction of systembuilder. These coordinates are all
    generated in Angstroms.

    Parameters
    ----------
    n_beads : int
        number of beads/residues for 1BPA chain.

    Returns
    -------
    bead_positions : list of list
        List of (x,y,z) length n_beads.

    """
    
    x_cycle = [0.000, 3.800, 5.700, 3.800, 0.000, -1.9000]
    y_cycle = [0.000, 0.000, 3.291, 6.582, 6.582, 3.291]
    
    bead_positions = []
    
    for i in range(0, n_beads):
        i_position = [x_cycle[i % 6], y_cycle[i % 6], (i//6) *5.0]
        bead_positions.append(i_position)
    return bead_positions
