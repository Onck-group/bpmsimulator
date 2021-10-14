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

def create_molecule_centroid_array(n_molecules, mol_width, padding, grid_type, mol_length=None):
    ""
    
    if grid_type == "cubic":
        return create_cubic_molecule_centroid_array(n_molecules, mol_width, padding)
    elif grid_type == "rectangular":
        return create_rectangular_molecule_centroid_array(n_molecules, mol_width, padding, mol_length)
    
def create_cubic_molecule_centroid_array(n_molecules,mol_width,padding):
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

def create_rectangular_molecule_centroid_array(n_molecules, mol_width, padding, mol_length):
    ""
    
    base_box_dimension = int(np.ceil(n_molecules ** (1/3)))
    LOGGER.info(f"n_molecules: {n_molecules} base box dimension: {base_box_dimension}")
    voxel_length = (mol_width + 2*padding)
    voxel_centroid_length = 0.5* voxel_length
    mol_length = 0.0 if mol_length is None else mol_length
    if (base_box_dimension-1)*voxel_centroid_length < mol_length:
        box_dimension_x = base_box_dimension - 1
        box_dimension_y = base_box_dimension - 1
        box_dimension_z = int(np.ceil(n_molecules/ (box_dimension_x * box_dimension_y)))
    else:
        box_dimension_x = base_box_dimension
        box_dimension_y = base_box_dimension
        box_dimension_z = base_box_dimension
    enclosing_box_dimension = np.array([voxel_length * box_dimension_x,
                                        voxel_length * box_dimension_y,
                                        voxel_length * box_dimension_z])
    centroid_array = []
    for i in range(box_dimension_x):
        for j in range(box_dimension_y):
            for k in range(box_dimension_z):
                voxel_centroid = [ i*voxel_length + voxel_centroid_length,
                                   j*voxel_length + voxel_centroid_length, 
                                    k*voxel_length + voxel_centroid_length]
                centroid_array.append(voxel_centroid)
    
    
    return np.array(centroid_array), enclosing_box_dimension
