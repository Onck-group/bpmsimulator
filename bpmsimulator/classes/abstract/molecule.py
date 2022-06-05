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
    def bead_index_range(self):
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
    def molecule_dimensions(self):
        """Molecule length in each of the three coordinate directions.

        Returns
        -------
        None.

        """
    
    @property
    @abstractmethod
    def molecule_length(self):
        """Maximum length of moelcule if fully stretched.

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
    def create_copy(self, monomer_id_start=None, bead_id_start=None, 
                    chain_id=None, molecule_id=None,
                    **kwargs):
        ""



    
    @abstractmethod
    def to_pdb(self):
        ""


    
    @abstractmethod
    def serialize(self, **kwargs):
        ""
        
class FoldedMolecule(ABC):
    """Abstract base class to define information related to folded molecules.
    
    3D shape should be fixed to some degree during simulations so constraint
    information should be stored.


    """
    
    @property
    @abstractmethod
    def constraint_map(self):
        ""
        
    @property
    @abstractmethod
    def constraint_distance(self):
        ""
        
    