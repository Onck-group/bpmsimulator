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
    def serialize(self):
        """Serialize internal infomration to a dictionary.
        

        Returns
        -------
        dict.
            Serialization of Bead information.

        """
    