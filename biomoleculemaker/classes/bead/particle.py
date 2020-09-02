# -*- coding: utf-8 -*-
"""
Script containing Particle class. A concrete implementation of Bead 

:Authors:
    Mark Driver <mdd31>
"""

import logging
import numpy as np
from biomoleculemaker.classes.abstract.bead import Bead

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Particle(Bead):
    """Simulation bead with mass and position."""
    
    def __init__(self, name, bead_id, position=[0,0,0], mass=0, charge=0, radius=0.6):
        """Initialise Particle object with required information.

        Parameters
        ----------
        name : str
            bead name.
        id : int
            bead ID.
        position : arraylike, optional
            Cartesian bead position. The default is [0,0,0].
        mass : float, optional
            Mass of the particle in Daltons. The default is 0.
        charge : float, optional
            The charge of the particle. The default is 0.
        radius : flaot, optional
            The particle radius in nm. The default is 0.6.

        Returns
        -------
        None.

        """
        self._name = name
        self._id = bead_id
        self._position = np.array(position)
        self._mass = mass
        self._charge = charge
        self._radius = radius
    
    def __eq__(self, other):
        """Check for equality of objects.

        Parameters
        ----------
        other : object
            Object to compare to.

        Returns
        -------
        bool
            is equal.

        """
        if not isinstance(other, Particle):
            return False
        if (self.name == other.name and self.id == other.id):
            return (
                np.allclose(self.position, other.position)
                and self.mass == other.mass
                and self.charge == other.charge
                and np.allclose(self.radius, other.radius)
                )
        else:
            return False
        
    
    @property
    def name(self):
        ""
        return self._name
    
    @name.setter
    def name(self, name):
        ""
        self._name = name

    @property        
    def position(self):
        ""
        return self._position
    
    @position.setter
    def position(self, position):
        ""
        if isinstance(position, np.ndarray):
            self._position = position
        else:
            self._position = np.array(position)
            
    @property
    def mass(self):
        ""
        return self._mass
        
    @mass.setter
    def mass(self, value):
        ""
        self._mass = value
    
    @property
    def charge(self):
        ""
        return self._charge
    @charge.setter
    def charge(self, value):
        ""
        self._charge = value
        
    @property
    def radius(self):
        ""
        return self._radius
    
    @radius.setter
    def radius(self, value):
        ""
        self._radius = value
    
    @property
    def id(self):
        """Bead ID.
        

        Returns
        -------
        None.

        """
        return self._id
    
    @id.setter
    def id(self, value):
        """
        

        Parameters
        ----------
        value : TYPE
            DESCRIPTION.

        Returns
        -------
        None.

        """
        self._id = value
    
    def serialize(self):
        ""
        return {"name": self.name, "position":self.position,
                "mass": self.mass, "charge":self.charge,
                "id":self.id,
                "radius":self.radius}