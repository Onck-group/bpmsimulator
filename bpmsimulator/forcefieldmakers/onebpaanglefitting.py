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
import scipy.optimize as sciopt
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

# http://docs.openmm.org/7.1.0/api-python/generated/simtk.openmm.openmm.CustomCompoundBondForce.html


def tabulated_potential_information():
    ""
    potential_information = {}
    for filename in onebpadata.get_angle_potential_filenames():
        angle_type = get_angle_type_from_filename(filename)
        if angle_type in angle_type_map().keys():
            dframe = read_tabulated_data(filename)
            value_array = dframe["V(theta)"]
            potential_information[angle_type_map()[angle_type]] = value_array.to_numpy()
    return potential_information
    

def get_angle_type_from_filename(filename_path):
    ""
    return filename_path.name.replace(".xvg","").split("_a")[-1]


def angle_type_map():
    """Angle potential type map using the 1 letter amino acid residue code.

    Returns
    -------
    dict
        number to residue pattern mapping.

    """
    return {"1":"G",
            "2":"P",
            "3":"X",
            "12":"GP",
            "22":"PP",
            "32":"XP"}


def gaussian_function(x, mu, sig, A, n):
    ""
    return A * np.exp(-np.power(x - mu, n) / (2 * np.power(sig, n)))


def function_fit(x_data, y_data, function):
    ""
    return sciopt.curve_fit(function, x_data, y_data)

def polynomial_fit_curve(x_data, y_data, poly_order):
    ""
    return np.polyfit(x_data, y_data, poly_order)

def create_plot(axis_range=[0.0,180,0.0,500]):
    ""
    try:
        import matplotlib.pyplot as plt
        figure = plt.Figure(figsize=(10,10))
        axis = figure.add_subplot(111)
        axis.axis(axis_range)
        axis.set_xlabel("Angle")
        axis.set_ylabel("Potential")
        return figure, axis
    except Exception as exc:
        LOGGER.error(exc)

def read_tabulated_data(filename):
    ""
    data = []
    with open(filename, "r") as in_file:
        for line in in_file.readlines():
            data.append([float(value) for value in line.split()])
    dframe = pandas.DataFrame(data=data,
                              columns=["Angle/Degrees", "V(theta)", "-dV(theta)"])
    dframe['Angle/Radians'] = dframe['Angle/Degrees'] * math.pi/180.0
    return dframe
