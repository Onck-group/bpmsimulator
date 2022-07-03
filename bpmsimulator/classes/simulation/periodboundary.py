# -*- coding: utf-8 -*-
"""

Class for PeriodicBoundary object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import math
import numpy as np
from openmm.vec3 import Vec3
from openmm import unit as Unit
import bpmsimulator.utils.geometryutils as geometryutils

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)


class PeriodicBoundary(object):
    """"""

    def __init__(self, x_vector, y_vector, z_vector, unit=Unit.angstrom):
        """Initialise Periodicboundary. Internal storage of vectors is in nm.

        The unit variable is used to determine input unit system to convert to
        nanometers for storage.

        Parameters
        ----------
        x_vector : TYPE
            DESCRIPTION.
        y_vector : TYPE
            DESCRIPTION.
        z_vector : TYPE
            DESCRIPTION.
        unit : TYPE, optional
            DESCRIPTION. The default is unit.angstrom.

        Returns
        -------
        None.

        """
        self.x_vector = x_vector * unit.conversion_factor_to(Unit.nanometer)
        self.y_vector = y_vector * unit.conversion_factor_to(Unit.nanometer)
        self.z_vector = z_vector * unit.conversion_factor_to(Unit.nanometer)

    def __str__(self):
        return repr(self)

    def __repr__(self):
        return "({}, {}, {})".format(self.x_vector, self.y_vector, self.z_vector)

    def __eq__(self, other):
        """"""
        if not isinstance(other, PeriodicBoundary):
            return False

        return (
            np.allclose(self.x_vector, other.x_vector)
            and np.allclose(self.y_vector, other.y_vector)
            and np.allclose(self.z_vector, other.z_vector)
        )

    @classmethod
    def from_molecule(cls, molecule, padding, box_type="cubic", unit=Unit.angstrom):
        """"""
        max_positions = molecule.maximum_coordinates
        min_positions = molecule.minimum_coordinates
        if box_type == "cubic":
            box_length = (max_positions["max"] - min_positions["min"]) + (2 * padding)
            return PeriodicBoundary(
                Vec3(box_length, 0.0, 0.0),
                Vec3(0.0, box_length, 0.0),
                Vec3(0.0, 0.0, box_length),
                unit=unit,
            )

    @classmethod
    def from_polymer_length(cls, polymer_length, unit=Unit.nanometer):
        """"""
        box_length = math.ceil(polymer_length / 12.0) + 12
        return PeriodicBoundary(
            Vec3(box_length, 0.0, 0.0),
            Vec3(0.0, box_length, 0.0),
            Vec3(0.0, 0.0, box_length),
            unit=unit,
        )

    @classmethod
    def from_specified_distance(cls, box_length, unit=Unit.angstrom):
        """"""
        return PeriodicBoundary(
            Vec3(box_length, 0.0, 0.0),
            Vec3(0.0, box_length, 0.0),
            Vec3(0.0, 0.0, box_length),
            unit=unit,
        )

    @classmethod
    def from_specified_distances(
        cls, box_length_x, box_length_y, box_length_z, unit=Unit.angstrom
    ):
        """"""
        return PeriodicBoundary(
            Vec3(box_length_x, 0.0, 0.0),
            Vec3(0.0, box_length_y, 0.0),
            Vec3(0.0, 0.0, box_length_z),
            unit=unit,
        )

    @classmethod
    def from_bead_positions(cls, bead_positions, padding, unit=Unit.angstrom):
        """"""
        max_coord = 0.0
        min_coord = 0.0
        LOGGER.info("Particle positions: %s", bead_positions)
        for position in bead_positions:
            if isinstance(position, Unit.Quantity):
                bead_max = np.max(position.value_in_unit(unit))
                bead_min = np.min(position.value_in_unit(unit))
            else:
                bead_max = np.max(position)
                bead_min = np.min(position)
            if bead_max > max_coord:
                max_coord = bead_max
            if bead_min < min_coord:
                min_coord = bead_min
        box_length = max_coord - min_coord + 2 * padding
        return PeriodicBoundary(
            Vec3(box_length, 0.0, 0.0),
            Vec3(0.0, box_length, 0.0),
            Vec3(0.0, 0.0, box_length),
            unit=unit,
        )

    def generate_extended_boundary(
        self, ref_vector_direction, vector_direction, scale_factor
    ):
        """"""
        ref_length = None
        if ref_vector_direction == "x":
            ref_length = self.x_vector.x
        elif ref_vector_direction == "y":
            ref_length = self.y_vector.y
        else:
            ref_length = self.z_vector.z

        extended_length = ref_length * scale_factor
        LOGGER.debug(f"ref vector: {ref_length} scaled vector: {extended_length}")
        x_vector = (
            self.x_vector
            if vector_direction != "x"
            else Vec3(extended_length, 0.0, 0.0)
        )
        y_vector = (
            self.y_vector
            if vector_direction != "y"
            else Vec3(0.0, extended_length, 0.0)
        )
        z_vector = (
            self.z_vector
            if vector_direction != "z"
            else Vec3(0.0, 0.0, extended_length)
        )
        return PeriodicBoundary(x_vector, y_vector, z_vector, unit=Unit.nanometer)

    def gromacs_box_vector(self):
        """"""
        x_distance = self.x_vector.x
        y_distance = self.y_vector.y
        z_distance = self.z_vector.z
        return np.array([x_distance, y_distance, z_distance])

    def enclosed_volume(self):
        """This returns the enclosed volume for periodic boundary conditions.

        Value is in nm^3.

        Returns
        -------
        TYPE
            DESCRIPTION.

        """
        return geometryutils.calculate_vec3_volume(
            self.x_vector, self.y_vector, self.z_vector
        )
