# -*- coding: utf-8 -*-
"""
Script containing methods to generate coordinates.

:Authors:
    Mark Driver <mdd31>
    Saber Shakibi <sbr-shakibi>
"""

import logging
import copy
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)


def helix_paralel_to_z(n_monomers,delta_theta,axial_scale,radius=4,theta_0=0):
    """This is a generic helix, generator that creates a general helical
        structure parallel to z axis where the center of the helix passes through
        the origin.

    Parameters
    ----------
    n_monomers  : Number of monomers (TYPE int.)
    radius      : The radius of the circle prependicular to the axial vector
        in Angstroms (TYPE float)
    delta_theta : Angle between projections of two adjacent beads the circle
        prependicular to the axial vector and the center of the circle.
    theta_0     : Starting phase shift for the values of theta
    axial_scale : The advancement in the axial direction in a complete rotation
        in Angtroms.
    

    Returns
    -------
    bead_positions : list of arrays
        Coordinates for each monomer in angstroms.

    """
    bead_positions= np.zeros([n_monomers,3])
    for i in range(0, n_monomers):
        bead_positions[i,0] = radius * np.cos(delta_theta*i+theta_0)
        bead_positions[i,1] = radius * np.sin(delta_theta*i+theta_0)
        bead_positions[i,2] = axial_scale * delta_theta / (2*np.pi) * i
    return bead_positions
    
def generate_generic_bead_helix(n_monomers,delta_theta=np.pi/10,axial_scale=45,axis_vector=[0.0,0.0,1.0],radius=4,
                                theta_0=0,bead_0_loc=[0,0,0]):
    """This is a generic helix, generator that creates a general helical structure.

    Parameters
    ----------
    n_monomers  : Number of monomers (TYPE int.)
    axis_vector : This is a vector that defines the axis of the hexlic.
        It does not have to be a unit vector. (TYPE list of three floats)
    radius      : The radius of the circle prependicular to the axial vector
        in Angstroms (TYPE float)
    delta_theta : Angle between projections of two adjacent beads the circle
        prependicular to the axial vector and the center of the circle.
    theta_0     : Starting phase shift for the values of theta
    axial_scale : The advancement in the axial direction in a complete rotation
        in Angtroms.
    bead_0_loc  : x, y and z components of the first bead in the helix in Angstroms.

    The chosen default values roughly correspond to GAGs.

    Returns
    -------
    bead_positions : list of arrays
        Coordinates for each monomer in angstroms.

    """
    
    ## Creating a helix parallel to z axis
    bead_positions = helix_paralel_to_z(n_monomers,delta_theta,axial_scale,
                                        radius=radius,theta_0=theta_0)
    
    
    ## Rotating the beads to make the helix axis parallel to axis_vector
    # Normalizing axis_vector
    axis_vector = axis_vector / np.sqrt(np.dot(axis_vector,axis_vector))
    #constructing a set of orthogonal unit vectors
    x_vec  =np.array([1, 0, 0])
    y_vec  =np.array([0, 1, 0])
    z_vec  =np.array([0, 0, 1])
    z_prime=axis_vector
    
    if abs(np.dot(axis_vector,x_vec))<0.9: # to avoid the case axis_vector || x_vec
        x_prime= x_vec - np.dot(x_vec,z_prime)*z_prime
        x_prime= x_prime / np.sqrt(np.dot(x_prime,x_prime))
        y_prime=np.cross(z_prime,x_prime)
    else:
        x_prime= y_vec - np.dot(y_vec,z_prime)*z_prime
        x_prime= x_prime / np.sqrt(np.dot(x_prime,x_prime))
        y_prime=np.cross(z_prime,x_prime)
    # Constructing the rotation matrix
    Rot_matrix=np.array([[np.dot(x_vec,x_prime), np.dot(x_vec,y_prime), np.dot(x_vec,z_prime)],
                        [np.dot(y_vec,x_prime), np.dot(y_vec,y_prime), np.dot(y_vec,z_prime)],
                        [np.dot(z_vec,x_prime), np.dot(z_vec,y_prime), np.dot(z_vec,z_prime)]])
    # Rotating the helix
    for i in range(0, n_monomers):
        bead_positions[i] = np.matmul(Rot_matrix,bead_positions[i])
        
    ## Translating the location of the first bead
    if not isinstance(bead_positions, type(None)):
        T = bead_0_loc-bead_positions[0]
        for i in range(0, n_monomers):
            bead_positions[i] = bead_positions[i] + T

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
    ribose_x = [
        2.69,
        -1.95,
        -5.84,
        -7.51,
        -6.31,
        -2.69,
        1.95,
        5.84,
        7.51,
        6.31,
    ]
    ribose_y = [7.02, 7.26, 4.73, 0.39, -4.1, -7.02, -7.26, -4.73, -0.39, 4.1]
    ribose_z = 1.93
    base_x = [
        0.89,
        -0.33,
        -1.42,
        -1.98,
        -1.78,
        -0.89,
        0.33,
        1.42,
        1.98,
        1.78,
    ]
    base_y = [
        1.79,
        1.97,
        1.4,
        0.3,
        -0.92,
        -1.79,
        -1.97,
        -1.4,
        -0.3,
        0.92,
    ]
    base_z = 0.0
    phosphate_x = [-0.66, -5.79, -8.71, -8.31, -4.73, 0.66, 5.79, 8.71, 8.31, 4.73]
    phosphate_y = [8.95, 6.85, 2.14, -3.39, -7.63, -8.95, -6.85, -2.14, 3.39, 7.63]
    phosphate_z = 2.02

    for n in range(n_monomers):
        bead_positions.append(
            np.array(
                [
                    [phosphate_x[n % 10], phosphate_y[n % 10], phosphate_z + n * 3.38],
                    [ribose_x[n % 10], ribose_y[n % 10], ribose_z + n * 3.38],
                    [base_x[n % 10], base_y[n % 10], base_z + n * 3.38],
                ]
            )
        )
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
        bead_positions.append(
            np.array(
                [[0.0, 0.0, 3.9 + n * 7.8], [0.0, 0.0, n * 7.8], [5.86, 0.0, n * 7.8]]
            )
        )
    bead_positions = list(reversed(bead_positions))
    return bead_positions


def generate_nucleic_acid_bead_box(n_monomers):
    """Generate bead coordinates in a cubic box.

    For a 3 particle nucleic acid model, like 3BPN. This is designed to be
    used with the creation of droplet simulation boxes.


    Parameters
    ----------
    n_monomers : int
        number of monomers for 3BPN chain.

    Returns
    -------
    bead_positions : list of list
        List of (x,y,z) length n_monomers

    """
    tmp = int(np.ceil(n_monomers ** (1 / 3)))
    max_index = tmp - 1
    LOGGER.debug(f"tmp: {tmp}")
    coords = []

    # x2 = int(np.ceil(2 * tmp) // 2 * 2 )
    # y2 = int(np.ceil(tmp) // 2 * 2 + 1)
    # z2 = int(np.ceil(n_monomers / x2 / y2))
    # LOGGER.debug(f"x2: {x2} y2: {y2} z2: {z2}")
    BB = 7.8

    idx = 0
    bead_unit_even = np.array(
        [
            [0.0, 0.0, +1.95],  # Phosphate
            [0.0, 0.0, -1.95],  # Ribose
            [-2.0, -2.0, -1.95],  # Base
        ]
    )
    bead_unit_odd = np.array(
        [
            [0.0, 0.0, -1.95],  # Phosphate
            [0.0, 0.0, +1.95],  # Ribose
            [+2.0, -2.0, +1.95],  # Base
        ]
    )
    x, y, z = 0, 0, 0
    last_grid_point = [0, 0, 0]
    active_x_direction = "+"
    active_y_direction = "+"
    active_z_direction = "+"
    active_axis = "z"
    while idx < n_monomers:
        LOGGER.debug(f"idx: {idx} x: {x} y: {y} z: {z}")
        if (x + y) % 2 == 1:
            coord_unit = copy.deepcopy(bead_unit_odd)
            # also traverse this in opposite z value direction.
        else:
            coord_unit = copy.deepcopy(bead_unit_even)
            # traverse in standard incremental z direction.

        z_shift = z * BB
        y_shift = y * BB / 2
        x_shift = x * BB / 2
        shift_vector = np.array([x_shift, y_shift, z_shift])
        coord_unit = coord_unit + shift_vector
        coords.append(coord_unit)
        idx += 1
        last_grid_point = [x, y, z]

        LOGGER.debug(f"last grid point: {last_grid_point}")
        if active_axis == "z":
            if active_z_direction == "+":
                z += 1
                LOGGER.debug(
                    f" z value: {z} tmp-1: {max_index} z< tmp-1: {z<max_index} z<5: {z<5}"
                )
                if z < max_index:

                    pass
                else:
                    LOGGER.debug("z < max index")
                    if active_y_direction == "+":
                        if y < max_index:
                            active_axis = "y"
                        else:
                            active_axis = "x"
                    elif active_y_direction == "-":
                        if y > 0:
                            active_axis = "y"
                        else:
                            active_axis = "x"

            elif active_z_direction == "-":
                z -= 1
                if z > 0:
                    pass
                else:
                    if (active_y_direction == "+" and y < max_index) or (
                        active_y_direction == "-" and y > 0
                    ):
                        active_axis = "y"
                    else:
                        active_axis = "x"
        elif active_axis == "y":
            if active_y_direction == "+":
                y += 1
                if z == max_index and active_z_direction == "+":
                    active_axis = "z"
                    active_z_direction = "-"
                elif z == 0 and active_z_direction == "-":
                    active_axis = "z"
                    active_z_direction = "+"
            elif active_y_direction == "-":
                y -= 1
                if z == max_index and active_z_direction == "+":
                    active_axis = "z"
                    active_z_direction = "-"
                elif z == 0 and active_z_direction == "-":
                    active_axis = "z"
                    active_z_direction = "+"
        elif active_axis == "x":
            if active_x_direction == "+":
                x += 1
                # LOGIC to determine how to reset y and z traversal
                if z == tmp - 1 and active_z_direction == "+":
                    active_axis = "z"
                    active_z_direction = "-"
                elif z == 0 and active_z_direction == "-":
                    active_axis = "z"
                    active_z_direction = "+"
                if y == 0 and active_y_direction == "-":
                    active_y_direction = "+"
                elif y == tmp - 1 and active_y_direction == "+":
                    active_y_direction = "-"
            else:
                raise IndexError("cannot traverse this way")
        else:
            raise ValueError("Axis not recognised")

    return list(reversed(coords))


def generate_bead_box(n_beads, BB=3.8):
    """This generates beads in a cubic box

    Optional method to generate positions when coordinates are not known.
    Does not produce optimised structures- designed to replicate method used
    for LLPS droplet simulations. These coordinates are all
    generated in Angstroms.

    Parameters
    ----------
    n_beads : int
        number of beads/residues for 1BPA chain.
    BB : float
        length between beads. Default is 3.8 Angstroms (for proteins).

    Returns
    -------
    bead_positions : list of list
        List of (x,y,z) length n_beads.

    """
    tmp = n_beads ** (1 / 3)
    coords = np.zeros((n_beads, 3))

    x2 = int(np.ceil(2 * tmp) // 2 * 2)
    y2 = int(np.ceil(tmp) // 2 * 2 + 1)
    z2 = int(np.ceil(n_beads / x2 / y2))

    idx = 0
    y = 0
    LOGGER.debug(f"tmp: {tmp} x2: {x2} y2: {y2} z2: {z2}")
    for z in range(z2):
        LOGGER.debug(f"Z loop: z: {z}, y: {y} idx: {idx}")
        if z != 0 and idx <= n_beads - 2:
            LOGGER.debug(f"Adding beads: {idx}")
            shift = [0, BB, 0]
            coords[idx + 1] = coords[idx] + shift
            idx += 1
            try:
                shift = [(-1) ** (z + y) * BB / 2, BB * np.sqrt(3) / 2, 0]
                coords[idx + 1] = coords[idx] + shift
                idx += 1

                shift = [(-1) ** (z + y + 1) * BB / 2, BB * np.sqrt(3) / 2, 0]
                coords[idx + 1] = coords[idx] + shift
                idx += 1

                shift = [0, BB, 0]
                coords[idx + 1] = coords[idx] + shift
                idx += 1
            except:
                break
        for y in range(y2):
            LOGGER.debug(f"Y loop: z: {z}, y: {y} idx: {idx}")
            if y != 0 and idx <= n_beads - 2:
                LOGGER.debug(f"Adding beads: {idx}")
                shift = [0, (-1) ** idx * BB / 2, (-1) ** z * BB * np.sqrt(3) / 2]
                coords[idx + 1] = coords[idx] + shift
                idx += 1

                try:
                    shift = [0, (-1) ** idx * BB / 2, (-1) ** z * BB * np.sqrt(3) / 2]
                    coords[idx + 1] = coords[idx] + shift
                    idx += 1
                except:
                    continue
            for x in range(x2 - 1):
                LOGGER.debug(f"X loop: z: {z}, y: {y} x:{x} idx: {idx}")
                if idx <= n_beads - 2:
                    LOGGER.debug(f"Adding beads: {idx}")
                    shift = [
                        (-1) ** (y + z) * BB * np.sqrt(3) / 2,
                        (-1) ** (idx + z) * BB / 2,
                        0,
                    ]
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
        i_position = [x_cycle[i % 6], y_cycle[i % 6], (i // 6) * 5.0]
        bead_positions.append(i_position)
    return bead_positions
