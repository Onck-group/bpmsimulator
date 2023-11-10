# -*- coding: utf-8 -*-
"""
Script containing Particle class. A concrete implementation of Bead.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import functools
import numpy as np
from bpmsimulator.classes.abstract.bead import Bead
from openmm import unit as Unit
from openmm.vec3 import Vec3

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class VirtualSite(Bead):
    """Simulation bead with mass and position."""

    def __init__(
        self,
        name,
        bead_id,
        defining_particles,
        position=[0, 0, 0],
        charge=0,
        diameter=0.6,
        element=None,
        hydrophobicity=0.0,
        unit=Unit.angstrom,
    ):
        """Initialise Particle object with required information.

        Parameters
        ----------
        name : str
            bead name.
        bead_id : int
            bead ID.
        defining_particles : list
            Particle IDs for defining relavtive position.
        position : arraylike, optional
            Cartesian bead position. The default is [0,0,0].
        mass : float, optional
            Mass of the particle in Daltons. The default is 0.
        charge : float, optional
            The charge of the particle. The default is 0.
        diameter : flaot, optional
            The particle diameter in nm. The default is 0.6.
        element : ,optional
            The
        hydrophobicity : float, optional
            The hydrophobicity of the particle, for use in Non-bonded
            energy calculations.

        Returns
        -------
        None.

        """
        self._name = name
        self._id = bead_id
        self._defining_particles = defining_particles
        self._position = np.array(position)
        self._mass = 0
        self._charge = charge
        self.diameter = diameter
        self._element = element
        self.hydrophobicity = hydrophobicity
        self._unit = unit

    def __eq__(self, other):
        """Check for equality of objects.

        Parameters
        ----------
        other : object
            Object to compare to.

        Returns
        -------
        bool
            is equal.

        """
        if not isinstance(other, VirtualSite):
            return False
        if self.name == other.name and self.id == other.id:
            return (
                np.allclose(self.position, other.position)
                and functools.reduce(
                    lambda i, j: i and j,
                    map(
                        lambda m, k: m == k,
                        self._defining_particles,
                        other._defining_particles,
                    ),
                    True,
                )
                and np.allclose(self.charge, other.charge)
                and np.allclose(self.hydrophobicity, other.hydrophobicity)
                and self.element == other.element
                and np.allclose(self.radius, other.radius)
            )
        else:
            return False

    def __repr__(self):
        ""
        return f"VirtualSite({self.name}, {self.id}, position={self.position}, mass={self.mass}, charge={self.charge},diameter={self.diameter}, hydrophobicity={self.hydrophobicity})"


    @property
    def name(self):
        """"""
        return self._name

    @name.setter
    def name(self, name):
        """"""
        self._name = name

    @property
    def element(self):
        """"""
        return self._element

    @property
    def defining_particles(self):
        """"""
        return self._defining_particles

    @property
    def position(self):
        """"""
        return self._position

    @position.setter
    def position(self, position):
        """"""
        if isinstance(position, np.ndarray):
            self._position = position
        else:
            self._position = np.array(position)

    @property
    def position_as_quantity(self):
        """"""
        return Unit.Quantity(
            value=Vec3(self.position[0], self.position[1], self.position[2]),
            unit=self._unit,
        )

    def create_copy(self, new_id, defining_particles=None):
        """"""
        if defining_particles is None:
            defining_particles = [part_id + (new_id-self.id) for part_id in self.defining_particles]
        return VirtualSite(
            self.name,
            new_id,
            defining_particles,
            position=self.position,
            charge=self.charge,
            diameter=self.diameter,
            element=self.element,
            hydrophobicity=self.hydrophobicity,
            unit=self.unit,
        )

    @property
    def mass(self):
        """"""
        return self._mass

    @mass.setter
    def mass(self, value):
        """"""
        self._mass = value

    @property
    def charge(self):
        """"""
        return self._charge

    @charge.setter
    def charge(self, value):
        """"""
        self._charge = value

    @property
    def hydrophobicity(self):
        """"""
        return self._hydrophobicity

    @hydrophobicity.setter
    def hydrophobicity(self, value):
        """"""
        self._hydrophobicity = value

    @property
    def radius(self):
        """"""
        return self._radius

    @property
    def diameter(self):
        """"""
        return self._diameter

    @diameter.setter
    def diameter(self, value):
        """"""
        self._diameter = value
        self._radius = value / 2.0

    @property
    def unit(self):
        """"""
        return self._unit

    @property
    def id(self):
        """Bead ID.


        Returns
        -------
        None.

        """
        return self._id

    @id.setter
    def id(self, value):
        """


        Parameters
        ----------
        value : TYPE
            DESCRIPTION.

        Returns
        -------
        None.

        """
        self._id = value

    def translate(self, translation_vector):
        """"""
        translated_position = np.add(self.position, translation_vector)
        return VirtualSite(
            self.name,
            self.id,
            self.defining_particles,
            position=translated_position,
            charge=self.charge,
            diameter=self.diameter,
            element=self.element,
            hydrophobicity=self.hydrophobicity,
            unit=self.unit,
        )

    def translate_self(self, translation_vector):
        """"""
        translated_position = np.add(self.position, translation_vector)
        self.position = translated_position

    def rotate(self, rotation_matrix):
        """"""
        rotated_position = np.dot(rotation_matrix, self.position)
        return VirtualSite(
            self.name,
            self.id,
            self.defining_particles,
            position=rotated_position,
            charge=self.charge,
            diameter=self.diameter,
            element=self.element,
            hydrophobicity=self.hydrophobicity,
            unit=self.unit,
        )

    def rotate_self(self, rotation_matrix):
        """"""
        rotated_position = np.dot(rotation_matrix, self.position)
        self.position = rotated_position

    def serialize(self):
        """"""
        return {
            "name": self.name,
            "position": self.position,
            "mass": self.mass,
            "charge": self.charge,
            "id": self.id,
            "diameter": self.diameter,
        }
