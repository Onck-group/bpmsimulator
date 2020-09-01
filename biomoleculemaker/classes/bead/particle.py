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
    
    def __init__(self, name, position=[0,0,0], mass=0, charge=0):
        """
        

        Parameters
        ----------
        name : TYPE
            DESCRIPTION.
        position : TYPE, optional
            DESCRIPTION. The default is [0,0,0].
        mass : float, optional
            The default is 0.

        Returns
        -------
        None.

        """
        self._name = name
        self._position = np.array(position)
        self._mass = mass
        self._charge = charge
    
    def __eq__(self, other):
        ""
        if not isinstance(other, Particle):
            return False
        return (self.name == other.name and 
                np.allclose(self.position, other.position))
        
    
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
    def serialize(self):
        ""
        return {"name": self.name, "position":self.position,
                "mass": self.mass, "charge":self.charge}