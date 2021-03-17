# -*- coding: utf-8 -*-
"""
Script containing methods to generate array of molecule centroid locations.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

def create_molecule_centroid_array(n_molecules, mol_width, padding):
    """Create array of centroids for molecules to be positioned on.
    
    We define a voxel to contain a single molecule, where:
        molecule_width +2 * padding
    is used to defined the length of a voxel side.
    
    The 

    Parameters
    ----------
    n_molecules : TYPE
        DESCRIPTION.
    mol_width : TYPE
        DESCRIPTION.
    padding : TYPE
        DESCRIPTION.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    box_dimension = int(np.ceil(n_molecules ** (1/3)))
    LOGGER.info("n_molecules: %d box dimension: %d", n_molecules, box_dimension)
    voxel_length = (mol_width + 2*padding)
    voxel_centroid_length = 0.5* voxel_length
    complete_box_length = box_dimension * voxel_length
    enclosing_box_dimension = np.array([complete_box_length, complete_box_length, complete_box_length])
    centroid_array = []
    for i in range(box_dimension):
        for j in range(box_dimension):
            for k in range(box_dimension):
                voxel_centroid = [ i*voxel_length + voxel_centroid_length,
                                   j*voxel_length + voxel_centroid_length, 
                                    k*voxel_length + voxel_centroid_length]
                centroid_array.append(voxel_centroid)
    
    
    return np.array(centroid_array), enclosing_box_dimension