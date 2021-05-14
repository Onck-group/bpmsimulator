# -*- coding: utf-8 -*-
"""
OpenMM API abstract classes.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OpenmmPotentialApi(ABC):
    """OpenMM Potential class interface"""
    
    @property
    @abstractmethod
    def openmm_potential(self):
        """OpenMM Force object representing the potential.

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
class OpenmmMoleculeApi(ABC):
    """OpenMM Potential class interface"""
    
    
    @property
    @abstractmethod
    def openmm_chain_positions(self):
        ""
    
    @abstractmethod
    def to_topology(self, **kwargs):
        ""
    
class OpenmmSystemApi(ABC):
    """OpenMM Potential class interface"""
    