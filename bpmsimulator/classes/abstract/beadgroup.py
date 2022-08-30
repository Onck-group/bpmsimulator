# -*- coding: utf-8 -*-
"""
BeadGroup abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod
from typing import Protocol

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class BeadGroup(ABC):
    """Abstract class to represent beads

    """
    
    @property
    @abstractmethod
    def particle_positions(self):
        """"""

    @property
    @abstractmethod
    def ordered_particle_positions(self):
        """"""

    @property
    @abstractmethod
    def particle_masses(self):
        """"""

    @property
    @abstractmethod
    def ordered_particle_masses(self):
        """"""

    @property
    @abstractmethod
    def bead_index_range(self):
        """"""
        
    @property
    @abstractmethod
    def centre_of_mass(self):
        """Centre of mass of domain.

        Returns
        -------
        np.array:
            Centre of mass of domain.

        """

    @property
    @abstractmethod
    def geometric_centroid(self):
        """Geometric centre of domain beads.


        Returns
        -------
        np.array:
            Geometric centre of domain.

        """

    @property
    @abstractmethod
    def minimum_coordinates(self):
        """Minimum coordinate values in each direction.

        Returns
        -------
        None.

        """

    @property
    @abstractmethod
    def maximum_coordinates(self):
        """Maximum coordinate values in each direction.

        Returns
        -------
        None.

        """

    @property
    @abstractmethod
    def dimensions(self):
        """Length in each of the three coordinate directions.

        Returns
        -------
        None.

        """

    @abstractmethod
    def translate(self, translation_vector):
        """Translate polymer and return updated polymer.

        Parameters
        ----------
        translation_vector : np.array
            Array of cartesian positions to translate polymer by.

        Returns
        -------
        polymer
            Polymer with updated position.

        """

    @abstractmethod
    def translate_self(self, translation_vector):
        """Translate polymer and overwrite polymer positions.

        Parameters
        ----------
        translation_vector : np.array
            Array of cartesian positions to translate polymer by.

        Returns
        -------
        None.

        """

    @abstractmethod
    def rotate(self, rotation_matrix):
        """Rotate polymer using given matrix.

        Parameters
        ----------
        rotation_matrix : np.array
            (3,3) matrix describing rotation operation.

        Returns
        -------
        polymer
            Polymer with updated position.

        """

    @abstractmethod
    def rotate_self(self, rotation_matrix):
        """Rotate polymer using given matrix, updating position.

        Parameters
        ----------
        rotation_matrix : np.array
            (3,3) matrix describing rotation operation.

        Returns
        -------
        None.

        """