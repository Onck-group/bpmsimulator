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


def generate_nucleic_acid_bead_chain(n_monomers):
    """Generate bead positions for a Coarse grain nucleic acid chain.
    
    Assumes 3 beads per monomer.

    Parameters
    ----------
    n_monomers : TYPE
        DESCRIPTION.

    Returns
    -------
    bead_positions : TYPE
        DESCRIPTION.

    """
    
    bead_positions = []
    for n in range(n_monomers):
        bead_positions.append(np.array([[0.0,0.0,n*7.8],
                                  [0.0,0.0, 3.9+n*7.8],
                                  [4.5,0.0,n*7.8]]))
    bead_positions = list(reversed(bead_positions))
    return bead_positions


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
