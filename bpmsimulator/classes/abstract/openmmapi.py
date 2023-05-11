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


class OpenmmNonBondedPotential(ABC):
    """openMM Non-bonded Potential Abstract class."""

    @abstractmethod
    def add_exclusion(self, particle1, particle2):
        """Add Exclusion to potential to ignore interactions between particles.

        Parameters
        ----------
        particle1 : particle
            First particle.
        particle2 : particle
            Second particle.

        Returns
        -------
        None.

        """


class OpenmmMoleculeApi(ABC):
    """OpenMM Molecule class interface"""

    @property
    @abstractmethod
    def openmm_chain_positions(self):
        """"""

    @abstractmethod
    def to_topology(self, **kwargs):
        """"""
    
    @property
    @abstractmethod
    def openmm_topology_chain(self):
        """"""

class OpenmmSystemApi(ABC):
    """OpenMM Potential class interface"""

    @property
    @abstractmethod
    def topology(self):
        """"""

    @property
    @abstractmethod
    def openmmsystem(self):
        """"""
