# -*- coding: utf-8 -*-
"""
Bead abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Bead(ABC):
    """Bead abstract class for simulations.
    
    A bead represents a single bead used in the description of a molecule. The
    Bead has a position, name, charge, id. It can be serialised to a dictionary.
    
    """
    
    @property
    @abstractmethod
    def position(self):
        """Bead Position in cartesian coordinates.

        Returns
        -------
        None.

        """
    
    @position.setter
    @abstractmethod
    def position(self, position):
        """Bead position setter. 

        Parameters
        ----------
        position : arraylike
            Cartesian bead position.

        Returns
        -------
        None.

        """
    
    @property
    @abstractmethod
    def position_as_quantity(self):
        """Position expressed as an OpenMM Quantity

        Returns
        -------
        None.

        """
        
    @abstractmethod
    def create_copy(self, new_id):
        """Create a duplicate of the particle with a new ID.

        Parameters
        ----------
        new_id : int
            New ID.

        Returns
        -------
        None.

        """
        
    
    @property
    @abstractmethod
    def name(self):
        """Bead name.

        Returns
        -------
        None.

        """

    @name.setter
    @abstractmethod
    def name(self, name):
        """Bead name setter.

        Parameters
        ----------
        name : str
            Bead name.

        Returns
        -------
        None.

        """

    @property
    @abstractmethod
    def element(self):
        """Particle element. Corresponds to Element symbol for OpenMM.
        

        Returns
        -------
        None.

        """

    @property
    @abstractmethod
    def charge(self):
        """
        

        Returns
        -------
        TYPE
            DESCRIPTION.

        """
    
    @charge.setter
    @abstractmethod
    def charge(self, value):
        ""
    
    @property
    @abstractmethod
    def hydrophobicity(self):
        """Bead hydrophobicity.

        Returns
        -------
        float
            DESCRIPTION.

        """
        
    @hydrophobicity.setter
    @abstractmethod
    def hydrophobicity(self, value):
        """Hydrophobicity value ot set.

        Parameters
        ----------
        value : TYPE
            DESCRIPTION.

        Returns
        -------
        None.

        """
    
    @property
    @abstractmethod
    def unit(self):
        """Unit for position.

        Returns
        -------
        None.

        """
    
    @property
    @abstractmethod
    def id(self):
        """Bead ID.
        

        Returns
        -------
        None.

        """
    
    @id.setter
    @abstractmethod
    def id(self, value):
        """Bead ID setter.

        Parameters
        ----------
        value : int
            bead ID.

        Returns
        -------
        None.

        """

    @abstractmethod
    def translate(self, translation_vector):
        """Translate bead and return updated bead.

        Parameters
        ----------
        translation_vector : np.array
            Array of cartesian positions to translate bead by.

        Returns
        -------
        bead
            Bead with updated position.

        """
        
    @abstractmethod
    def translate_self(self, translation_vector):
        """Translate bead and overwrite Bead position.

        Parameters
        ----------
        translation_vector : np.array
            Array of cartesian positions to translate bead by.

        Returns
        -------
        None.

        """

    @abstractmethod
    def rotate(self, rotation_matrix):
        """Rotate bead using given matrix.
        

        Parameters
        ----------
        rotation_matrix : np.array
            (3,3) matrix describing rotation operation.

        Returns
        -------
        bead
            Bead with updated position.

        """
    
    @abstractmethod
    def rotate_self(self, rotation_matrix):
        """Rotate bead using given matrix, updating position.

        Parameters
        ----------
        rotation_matrix : np.array
            (3,3) matrix describing rotation operation.

        Returns
        -------
        None.

        """
    
    @abstractmethod
    def serialize(self):
        """Serialize internal infomration to a dictionary.
        

        Returns
        -------
        dict.
            Serialization of Bead information.

        """
    