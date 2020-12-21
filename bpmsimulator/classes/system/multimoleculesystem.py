# -*- coding: utf-8 -*-
"""

Class for a multi molecule system object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import simtk.openmm as mm
from simtk.openmm import app
from simtk import unit
from bpmsimulator.classes.abstract.systemcore import CoreSystem
from bpmsimulator.classes.abstract.extendedsystem import ExtendedSystem
from bpmsimulator.classes.periodboundary import PeriodicBoundary

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class MultiMoleculeSystem(CoreSystem,ExtendedSystem):
    """System object"""
    
    def __init__(self,potentials=None, molecules=None,box_length=None):
        """Initialise new system object.

        Returns
        -------
        None.

        """
        self._molecules = molecules
        self._periodic_boundaryconditions = self._calc_periodic_boundary(box_length)
        self._openmmsystem = self._create_openmmsystem()
    
    def _calc_periodic_boundary(self, box_length):
        ""
        if box_length:
            return PeriodicBoundary.from_specified_distance(box_length)
        else:
            return PeriodicBoundary.from_bead_positions(self.ordered_positions, 50.0)
    
    @property
    def molecules(self):
        ""
        return self._molecules
    
    def add_molecule(self, molecule):
        ""
        
    
    @property
    def periodic_boundaryconditions(self):
        ""
        return self._periodic_boundaryconditions
    
    

    @property
    def forces(self):
        ""
        return None
        
    @property
    def positions(self):
        ""
    
    @property
    def ordered_positions(self):
        """Ordered positions using quantities. 

        Returns
        -------
        list
            Simulation particle positions as simtk.unit.Quantity.

        """
    
    @property
    def topology(self):
        ""
    
    def _create_openmmsystem(self):
        ""
    
    @property
    def openmmsystem(self):
        ""
        