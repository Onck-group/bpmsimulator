# -*- coding: utf-8 -*-
"""
Polymer abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Polymer(ABC):
    """"""
    
    @property
    @abstractmethod
    def monomers(self):
        ""

    @property
    @abstractmethod
    def particle_positions(self):
        ""
    
    @property
    @abstractmethod
    def ordered_particle_positions(self):
        ""
    
    @property
    @abstractmethod
    def particle_masses(self):
        ""    
    
    @property
    @abstractmethod
    def ordered_particle_masses(self):
        ""

    @property
    @abstractmethod
    def bondmap(self):
        ""
    
    @property
    @abstractmethod
    def potentials(self):
        ""
    
    @property
    @abstractmethod
    def bonding_pairs(self):
        ""
    
    @property
    @abstractmethod
    def angular_trios(self):
        ""
    
    @property
    @abstractmethod
    def dihedral_quartets(self):
        ""
    
    @property
    @abstractmethod
    def openmm_topology_chain(self):
        ""
    
    @property
    @abstractmethod
    def openmm_chain_positions(self):
        ""
    
    @property
    @abstractmethod
    def centre_of_mass(self):
        """Centre of mass of polymer.

        Returns
        -------
        np.array:
            Centre of mass of polymer.

        """
    
    @property
    @abstractmethod
    def geometric_centroid(self):
        """Geometric centre of polymer beads.
        

        Returns
        -------
        np.array:
            Geometric centre of polymer.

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

    
    @abstractmethod
    def to_pdb(self):
        ""
    
    @abstractmethod
    def to_itp(self, **kwargs):
        ""
    
    @abstractmethod
    def to_ndx(self, **kwargs):
        ""
        
    @abstractmethod
    def to_topology(self, **kwargs):
        ""
    
    @abstractmethod
    def serialize(self, **kwargs):
        ""
        
