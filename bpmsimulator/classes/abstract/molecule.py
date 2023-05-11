# -*- coding: utf-8 -*-
"""
Molecule abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod
from typing import Protocol

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class Molecule(ABC):
    """"""

    @property
    @abstractmethod
    def molecule_id(self):
        """"""

    @property
    @abstractmethod
    def bondmap(self):
        """"""

    @property
    @abstractmethod
    def potentials(self):
        """"""

    @property
    @abstractmethod
    def bonding_pairs(self):
        """"""

    @property
    @abstractmethod
    def angular_trios(self):
        """"""

    @property
    @abstractmethod
    def dihedral_quartets(self):
        """"""

    @property
    @abstractmethod
    def molecule_dimensions(self):
        """Molecule length in each of the three coordinate directions.

        Returns
        -------
        None.

        """

    @property
    @abstractmethod
    def molecule_length(self):
        """Maximum length of molecule if fully stretched.

        Returns
        -------
        None.

        """

    @abstractmethod
    def has_same_topology(self, other):
        """Check if the two molecules have the same topology.

        Asserts if the name and residues are the same between two Molecule
        instances, if they are the same type.

        Parameters
        ----------
        other : Molecule
            Molecule to compare to.

        Returns
        -------
        boolean:


        """

    @abstractmethod
    def create_copy(
        self,
        monomer_id_start=None,
        bead_id_start=None,
        chain_id=None,
        molecule_id=None,
        **kwargs
    ):
        """"""

    @abstractmethod
    def to_pdb(self):
        """"""

    @abstractmethod
    def serialize(self, **kwargs):
        """"""

class Domain(ABC):
    """Abstract base class to define information related to a molecule domain.
    
    """
    
    @abstractmethod
    def beads_to_pdb(self):
        """"""
    
    @abstractmethod
    def bonds_to_pdb(self):
        """"""

class FoldedDomain(ABC):
    """Abstract base class to define information related to folded domains.

    3D shape should be fixed to some degree during simulations so constraint
    information should be stored.


    """

    @property
    @abstractmethod
    def constraint_map(self):
        """"""

    @property
    @abstractmethod
    def constraint_distance(self):
        """"""
