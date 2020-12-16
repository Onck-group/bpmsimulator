# -*- coding: utf-8 -*-
"""

Class for System object.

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

class PeriodicBoundary(object):
    """"""
    
    def __init__(self, x_vector, y_vector, z_vector, unit=Unit.angstrom):
        """Initialise Periodicboundary. Internal storage of vectors is in nm.
        
        The unit variable is used to determine input unit system to convert to 
        nanometers for storage.

        Parameters
        ----------
        x_vector : TYPE
            DESCRIPTION.
        y_vector : TYPE
            DESCRIPTION.
        z_vector : TYPE
            DESCRIPTION.
        unit : TYPE, optional
            DESCRIPTION. The default is unit.angstrom.

        Returns
        -------
        None.

        """
        self.x_vector = x_vector * unit.conversion_factor_to(Unit.nanometer)
        self.y_vector = y_vector * unit.conversion_factor_to(Unit.nanometer)
        self.z_vector = z_vector * unit.conversion_factor_to(Unit.nanometer)
        
    
    def __str__(self):
        return repr(self)
    
    def __repr__(self):
        return "({}, {}, {})".format(self.x_vector, self.y_vector, self.z_vector)
    
    
    
    def __eq__(self, other):
        ""
        if not isinstance(other, PeriodicBoundary):
            return False
        
        return (np.allclose(self.x_vector, other.x_vector)
                and np.allclose(self.y_vector,other.y_vector)
                and np.allclose(self.z_vector,other.z_vector))
    
    @classmethod
    def from_molecule(cls, molecule, padding, box_type="cubic", unit=Unit.angstrom):
        ""
        max_positions = molecule.maximum_coordinates
        min_positions = molecule.minimum_coordinates
        if box_type=="cubic":
            box_length = (max_positions["max"]-min_positions["min"]) + (2*padding)
            return PeriodicBoundary(Vec3(box_length,0.0, 0.0),
                                    Vec3(0.0,box_length,0.0),
                                    Vec3(0.0,0.0,box_length), unit=unit)
            
        
        
    @classmethod
    def from_polymer_length(cls, polymer_length, unit=Unit.angstrom):
        ""
        box_length = math.ceil(polymer_length/12.0)+12
        return PeriodicBoundary(Vec3(box_length,0.0, 0.0),
                                Vec3(0.0,box_length,0.0),
                                Vec3(0.0,0.0,box_length), unit=Unit.angstrom)
        