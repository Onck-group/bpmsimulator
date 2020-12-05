# -*- coding: utf-8 -*-
"""

Class for System object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import simtk.openmm as mm
from bpmsystemassembler.classes.periodboundary import PeriodicBoundary

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class SingleMoleculeSystem(object):
    """System object"""
    
    
    def __init__(self,molecule, pbc_type="length"):
        """Initialise new system object.

        Returns
        -------
        None.

        """
        self._molecule = molecule
        self._periodic_boundaryconditions = self.calc_periodic_boundary(pbc_type)
    
    def calc_periodic_boundary(self, pbc_type):
        ""
        if pbc_type == "length":
            return PeriodicBoundary.from_polymer_length(len(self.molecule.monomers))
        else:
            None
    
    @property
    def molecules(self):
        ""
        return {self.molecule.name:self.molecule}
    
    @property
    def molecule(self):
        return self._molecule
    
    @property
    def periodic_boundaryconditions(self):
        ""
        return self._periodic_boundaryconditions

    @property
    def forces(self):
        ""
        return list(self.molecules.values())[0].potentials
        
    @property
    def positions(self):
        ""
        return list(self.molecules.values())[0].particle_positions
    
    
    
    @property
    def topology(self):
        ""
    
    
    def openmmsystem(self):
        ""