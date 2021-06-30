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

def generate_glycosamin_bead_helix(n_monomers):
    """Generate bead positions for a Coarse grained glycosamine chain.
    
    Creates a helical structure.

    Parameters
    ----------
    n_monomers : TYPE
        DESCRIPTION.

    Returns
    -------
    bead_positions : list of arrays
        Coordinates for each monomer.

    """
    bead_positions = None
    #TODO logic to create coordinates.
    return bead_positions


def generate_nucleic_acid_bead_helix(n_monomers):
    """Generate bead positions for a Coarse grain nucleic acid chain.
    
    Assumes 3 beads per monomer. Adopts a helical like distribution.

    Parameters
    ----------
    n_monomers : int
        Number of monomers.

    Returns
    -------
    bead_positions : TYPE
        DESCRIPTION.

    """
    
    bead_positions = []
    ribose_x =[2.69, -1.95, -5.84, -7.51, -6.31, -2.69,  1.95,  5.84,  7.51,
        6.31,]
    ribose_y = [7.02,  7.26,  4.73,  0.39, -4.1 , -7.02, -7.26, -4.73, -0.39,
        4.1]
    ribose_z = 1.93
    base_x = [0.89, -0.33, -1.42, -1.98, -1.78, -0.89,  0.33,  1.42,  1.98,
        1.78, ]
    base_y =[1.79,  1.97,  1.4 ,  0.3 , -0.92, -1.79, -1.97, -1.4 , -0.3 ,
        0.92,]
    base_z = 0.0
    phosphate_x = [-0.66, -5.79, -8.71, -8.31, -4.73,  0.66,  5.79,  8.71,  8.31,
        4.73]
    phosphate_y =[8.95,  6.85,  2.14, -3.39, -7.63, -8.95, -6.85, -2.14,  3.39,
        7.63]
    phosphate_z = 2.02
    
    for n in range(n_monomers):
        bead_positions.append(np.array([[phosphate_x[n%10],phosphate_y[n%10],phosphate_z+n*3.38],
                                  [ribose_x[n%10],ribose_y[n%10], ribose_z+n*3.38],
                                  [base_x[n%10],base_y[n%10],base_z+n*3.38]]))
    bead_positions = list(reversed(bead_positions))
    return bead_positions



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
        bead_positions.append(np.array([[0.0,0.0,3.9+n*7.8],
                                  [0.0,0.0, n*7.8],
                                  [5.86,0.0,n*7.8]]))
    bead_positions = list(reversed(bead_positions))
    return bead_positions


def generate_bead_box(n_beads):
    """This generates beads in a cubic box
    
    Optional method to generate positions when coordinates are not known.
    Does not produce optimised structures- designed to replicate method used
    for LLPS droplet simulations. These coordinates are all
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
    tmp = n_beads ** (1/3)
    coords = np.zeros((n_beads, 3))

    x2 = int(np.ceil(2 * tmp) // 2 * 2 )
    y2 = int(np.ceil(tmp) // 2 * 2 + 1)
    z2 = int(np.ceil(n_beads / x2 / y2))

    BB = 3.8

    idx = 0
    y= 0
    
    for z in range(z2):
        if z != 0 and idx <= n_beads - 2:
            shift = [0, BB, 0]
            coords[idx + 1] = coords[idx] + shift
            idx += 1

            shift = [(-1) ** (z+y) * BB / 2, BB * np.sqrt(3) / 2, 0]
            coords[idx + 1] = coords[idx] + shift
            idx += 1

            shift = [(-1) ** (z+y+1) * BB / 2, BB * np.sqrt(3) / 2, 0]
            coords[idx + 1] = coords[idx] + shift
            idx += 1

            shift = [0, BB, 0]
            coords[idx + 1] = coords[idx] + shift
            idx += 1
        for y in range(y2):
            if y != 0 and idx <= n_beads - 2:
                shift = [0, (-1) ** idx * BB / 2, (-1) ** z * BB * np.sqrt(3) / 2]
                coords[idx + 1] = coords[idx] + shift
                idx += 1

                try:
                    shift = [0, (-1) ** idx * BB / 2, (-1) ** z * BB * np.sqrt(3) / 2]
                    coords[idx + 1] = coords[idx] + shift
                    idx += 1
                except: continue
            for x in range(x2 - 1):
                if idx <= n_beads - 2:
                    shift = [(-1) ** (y + z) * BB * np.sqrt(3) / 2, (-1) ** (idx + z) * BB / 2, 0]
                    coords[idx + 1] = coords[idx] + shift
                    idx += 1
    return coords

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
