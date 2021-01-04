# -*- coding: utf-8 -*-
"""
Bonding potential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import math
import numpy as np
import pandas
import simtk.openmm as mm
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

# http://docs.openmm.org/7.1.0/api-python/generated/simtk.openmm.openmm.CustomCompoundBondForce.html

def create_2D_dihedral_function():
    """Continuous2Dfunction construction for angle.
    
    Based on answer to issue: https://github.com/openmm/openmm/issues/1434 . 
    

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    angle_data = tabulated_potential_information()
    tabulated_data = [angle_data["GG"],
                      angle_data["GP"],
                      angle_data["GX"],
                      angle_data["PG"],
                      angle_data["PP"],
                      angle_data["PX"],
                      angle_data["XG"],
                      angle_data["XP"],
                      angle_data["XX"],]
    flattened_array = np.array(tabulated_data).T.ravel()
    return mm.Continuous2DFunction(9, 36001, flattened_array, 0, 8, -math.pi, math.pi)

def tabulated_potential_information():
    ""
    potential_information = {}
    for filename in onebpadata.get_dihedral_potential_filenames():
        dihedral_type = get_dihedral_type_from_filename(filename)
        if dihedral_type in dihedral_type_map().keys():
            dframe = read_tabulated_data(filename)
            value_array = dframe["V(phi)"]
            potential_information[dihedral_type_map()[dihedral_type]] = value_array.to_numpy()
    return potential_information
    

def get_dihedral_type_from_filename(filename_path):
    ""
    return filename_path.name.replace(".xvg","").split("_d")[-1]


def dihedral_type_map():
    """Angle potential type map using the 1 letter amino acid residue code.

    Returns
    -------
    dict
        number to residue pattern mapping.

    """
    return {"11": 'GG', 
            "12": 'GP',
            "13": 'GX',
            "21": 'PG',
            "22": 'PP', 
            "23": 'PX',
            "31": 'XG',
            "32": 'XP',
            "33":'XX',}

def read_tabulated_data(filename):
    ""
    data = []
    with open(filename, "r") as in_file:
        for line in in_file.readlines():
            data.append([float(value) for value in line.split()])
    dframe = pandas.DataFrame(data=data,
                              columns=["Angle/Degrees", "V(phi)", "-dV(phi)"])
    dframe['Angle/Radians'] = dframe['Angle/Degrees'] * math.pi/180.0
    return dframe