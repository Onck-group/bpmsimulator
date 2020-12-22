# -*- coding: utf-8 -*-
"""
Monomer abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Monomer(ABC):
    """"""
    
    @property
    @abstractmethod
    def monomer_id(self):
        ""
    
    @property
    @abstractmethod
    def monomer_type(self):
        ""
    
    @property
    @abstractmethod
    def chain_id(self):
        ""
    
    @property
    @abstractmethod
    def chain_position(self):
        ""
    

    @property
    @abstractmethod
    def internal_bonds(self):
        ""
    
    @property
    @abstractmethod
    def beads(self):
        ""
    
    @property
    @abstractmethod
    def ordered_beads(self):
        """Ordered list of beads.
        

        Returns
        -------
        List:
            Ordered list of beads in monomer.

        """
        
    
    @property
    @abstractmethod
    def masses(self):
        """Masses by bead.

        Returns
        -------
        dict :
            Bead_id: mass pair for all beads in monomer.

        """
    
    @property
    @abstractmethod
    def ordered_masses(self):
        """Masses ordered by bead ID.

        Returns
        -------
        list :
            masses in monomer ordered by bead ID.

        """
    
    @property
    @abstractmethod
    def positions(self):
        ""
    
    @property
    @abstractmethod
    def ordered_positions(self):
        """Positions ordered by bead ID.

        Returns
        -------
        list :
            positions in monomer ordered by bead ID.

        """
    
    @property
    @abstractmethod
    def ordered_positions_as_quantities(self):
        """Positions ordered by Bead ID as Quantity objects.

        Returns
        -------
        None.

        """
    
    @property
    @abstractmethod
    def core_position(self):
        ""
    
    @property
    @abstractmethod
    def centre_of_mass(self):
        """Centre of mass of monomer.

        Returns
        -------
        np.array:
            Centre of mass of monomer.

        """
    
    @property
    @abstractmethod
    def geometric_centroid(self):
        """Geometric centre of monomer beads.
        

        Returns
        -------
        np.array:
            Geometric centre of monomer.

        """
    
    @abstractmethod
    def translate(self, translation_vector):
        """Translate monomer and return updated monomer.

        Parameters
        ----------
        translation_vector : np.array
            Array of cartesian positions to translate monomer by.

        Returns
        -------
        monomer
            Monomer with updated position.

        """
        
    @abstractmethod
    def translate_self(self, translation_vector):
        """Translate monomer and overwrite monomer position.

        Parameters
        ----------
        translation_vector : np.array
            Array of cartesian positions to translate monomer by.

        Returns
        -------
        None.

        """

    @abstractmethod
    def rotate(self, rotation_matrix):
        """Rotate monomer using given matrix.
        

        Parameters
        ----------
        rotation_matrix : np.array
            (3,3) matrix describing rotation operation.

        Returns
        -------
        monomer
            Monomer with updated position.

        """
    
    @abstractmethod
    def rotate_self(self, rotation_matrix):
        """Rotate monomer using given matrix, updating position.

        Parameters
        ----------
        rotation_matrix : np.array
            (3,3) matrix describing rotation operation.

        Returns
        -------
        None.

        """


    @abstractmethod
    def create_copy(self, monomer_id, chain_id):
        ""
        
    @abstractmethod
    def to_pdb(self):
        ""
        
    @abstractmethod
    def serialize(self):
        ""