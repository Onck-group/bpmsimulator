# -*- coding: utf-8 -*-
"""
Potential abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Potential(ABC):
    """Potential Abstract class."""
    
    @property
    @abstractmethod
    def parameters(self):
        """Parameters in potential energy function.

        Returns
        -------
        list

        """
    
    @property
    @abstractmethod
    def constants(self):
        """Constants in the potential energy function

        Returns
        -------
        dict.

        """
    
    @property
    @abstractmethod
    def potential_type(self):
        """Potential type.
        
        Used to detail the type and implementation used, which is useful in
        serialisation.

        Returns
        -------
        tuple.

        """
    
    @property
    @abstractmethod
    def openmm_potential(self):
        """OpenMM Force object representing the potential.

        Returns
        -------
        None.

        """
    
    @abstractmethod
    def initalise_globalparameters(self):
        """

        Returns
        -------
        None.

        """
    
    @abstractmethod
    def add_force(self, **kwargs):
        """

        Parameters
        ----------
        **kwargs : TYPE
            DESCRIPTION.

        Returns
        -------
        None.

        """
    
    @property
    @abstractmethod
    def functional_form(self):
        ""
    
    @abstractmethod
    def to_itp(self, **particles):
        ""
        
    @abstractmethod
    def serialize(self):
        ""
        