# -*- coding: utf-8 -*-
"""
Geometry util methods.

For manipulation of molecule coordinates.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import math
import numpy as np


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def calculate_geometric_centroid_vector(positions):
    """Calculate the centroid position of the particle coordinates given.

    Parameters
    ----------
    positions : np.array
        Array of particle coordinates, shape (natom,3).

    Returns
    -------
    centroid_vector : np.array
        Centroid vector position. Array shape (3,).

    """
    LOGGER.info("Setting sums of x, y,z coordinates and position count == 0.")
    coord_vector_sum = np.zeros((3))

    position_count = 0

    LOGGER.info("Going to iterate over all positions.")
    for position in positions:
        LOGGER.debug("Adding position coordinates to total sums. Position: %s", position)
        coord_vector_sum = np.add(coord_vector_sum, position)

        position_count += 1

    LOGGER.info("Calculating mean x, y, z coordinates.")

    centroid_vector = coord_vector_sum / position_count
    LOGGER.debug("Calculated Geomtric centroid_vector is: %s", centroid_vector)

    return centroid_vector

def calculate_mass_centroid_vector(positions, masses):
    ""
    mass_weighted_sum = np.zeros((3))
    total_mass = np.sum(masses)
    for position, particle_mass in zip(positions, masses):
        mass_weighted_sum = np.add(mass_weighted_sum, particle_mass*position)
    centroid_vector = mass_weighted_sum / total_mass
    LOGGER.debug("Calculated Mass weighted centroid_vector is: %s", centroid_vector)
    return centroid_vector

def generate_rotation_matrix_degrees(axis, theta_in_degrees):
    """Generate rotation matrix for axis and theta in degrees.

    Uses the Euler-Rodrigues formula to generate the matrix. Based on question
    answer: `here http://stackoverflow.com/questions/6802577/python-rotation-of-3d-vector`

    Parameters
    ----------
    axis : np.array
        (3,) array for Axis.
    theta_in_degrees : float
        Angle in degrees.

    Raises
    ------
    ValueError
        raised if rotation about [0,0,0] is attempted.

    Returns
    -------
    np.array
        Rotation matrix.

    See Also
    --------
    Euler-Rodrigeus formula: `here http://en.wikipedia.org/wiki/Euler%E2%80%93Rodrigues_parameters`_
    """
    theta_in_radians = math.radians(theta_in_degrees)
    return generate_rotation_matrix_radians(axis, theta_in_radians)

def generate_rotation_matrix_radians(axis, theta_in_radians):
    """Generate rotation matrix for axis and theta in radians.

    Uses the Euler-Rodrigues formula to generate the matrix. Based on question
    answer: `here http://stackoverflow.com/questions/6802577/python-rotation-of-3d-vector`

    Parameters
    ----------
    axis : np.array
        (3,) array for Axis.
    theta_in_radians : float
        Angle in radians.

    Raises
    ------
    ValueError
        raised if rotation about [0,0,0] is attempted.

    Returns
    -------
    np.array
        Rotation matrix.

    See Also
    --------
    Euler-Rodrigeus formula: `here http://en.wikipedia.org/wiki/Euler%E2%80%93Rodrigues_parameters`_
    """
    if not (axis - np.array([0, 0, 0])).any():
        LOGGER.debug("Can't rotate about [0, 0, 0]")
        raise ValueError("Can't rotate about [0, 0, 0]")
    else:
        axis = axis / math.sqrt(np.dot(axis, axis))

        a = math.cos(theta_in_radians / 2)
        b, c, d = -axis * math.sin(theta_in_radians / 2)

        return np.array(
            [
                [
                    a * a + b * b - c * c - d * d,
                    2 * (b * c - a * d),
                    2 * (b * d + a * c),
                ],
                [
                    2 * (b * c + a * d),
                    a * a + c * c - b * b - d * d,
                    2 * (c * d - a * b),
                ],
                [
                    2 * (b * d - a * c),
                    2 * (c * d + a * b),
                    a * a + d * d - b * b - c * c,
                ],
            ]
        )
