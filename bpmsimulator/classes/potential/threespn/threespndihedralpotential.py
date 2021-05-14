# -*- coding: utf-8 -*-
"""
Bonding potential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import simtk.openmm as mm
from simtk import unit
from simtk.unit.quantity import Quantity
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.gromacsapi import GromacsPotentialApi
from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi
import bpmsimulator.information.threespndata as threespndata
import bpmsimulator.forcefieldmakers.threespnffgenerator as threespnffgenerator

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class ThreeSPNDihedralPotential(Potential, GromacsPotentialApi, OpenmmPotentialApi):
    """3SPN Diheral potential. 
    
    All bonds have the same force constant, but different equilibrium angles."""
    
    def __init__(self,):
        """Initialise potential.

        Returns
        -------
        None.

        """
        self._openmm_potential = threespnffgenerator.create_torsion_potential()
        self._parameters = ["phi"]
        self._function = self._openmm_potential.getEnergyFunction()
        
    @property
    def constants(self):
        ""
        return {}
    
    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "BONDED", "ThreeSPNDihedralPotential"
    
    @property
    def functional_form(self):
        ""
        return self._function
    
    @property
    def parameters(self):
        ""
        return self._parameters
    
    @property
    def openmm_potential(self):
        ""
        return self._openmm_potential
    
    
    def add_force(self, particle1, particle2, particle3, particle4):
        ""
        dihedral_type = self._dihedral_type(particle1, particle2, particle3, particle4)
        parameters = [threespndata.EQUILBRIUM_TORSION_ANGLES[dihedral_type]]
        self.openmm_potential.addTorsion(particle1.id, particle2.id, particle3.id,
                                         particle4.id, parameters)
    
    
    def _dihedral_type(self, particle1, particle2, particle3, particle4):
        ""
        first_number = 5 
        lastnumber = 3
        return "{}{}{}{}{}{}".format(first_number, particle1.name, particle2.name,
                                     particle3.name, particle4.name, lastnumber)
    
    def initalise_globalparameters(self):
        """Initialise global parameters for bond: none are required. Nothing is done.

        Returns
        -------
        None.

        """
     
    
        
    def to_itp(self, particle1, particle2, particle3, particle4):
        ""
        dihedral_type = self._dihedral_type(particle1, particle2, particle3, particle4)
        table_number = threespndata.TORSION_TYPE_MAP[dihedral_type]
        itp_line = '{:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d}'.format(particle1.id +1,
                                                                     particle2.id+1,
                                                                     particle3.id+1, 
                                                                     particle4.id+1, 8, table_number, 1)
        return itp_line

    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}