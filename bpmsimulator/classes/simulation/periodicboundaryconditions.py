# -*- coding: utf-8 -*-
"""

Class for PeriodicBoundaryconditions object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import math
import numpy as np
from simtk.openmm.vec3 import Vec3
from simtk import unit as Unit
import enum

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class PeriodicBoundaryConditions(object):
    """"""
    
    def __init__(self, initial_periodic_boundary, sim_type, **kwargs):
        ""
        
        self._initial_periodic_boundary = initial_periodic_boundary
        self._sim_type = sim_type
        
        
    def get_initial_pbcs(self):
        ""
        #for use in initial simulation steps
        return self._initial_periodic_boundary
    
    def set_secondary_pbcs(self, **kwargs):
        ""
    
    def get_secondary_pbcs(self, **kwargs):
        ""
        #for use after box expansion/contraction in multi-molecule simulations- default to initial for single molecule
        
        
        
        
class SimulationType(enum.Flag):
    """Enum of different types of periodic boundary conditions required for the simulation.
    
    This informs the information that is returned for different system calls
    on the PeriodicBoundaryConditions class. 
    """
    SINGLEMOL = 1
    DROPLET = 2
    