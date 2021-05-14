# -*- coding: utf-8 -*-
"""
Angle potential class.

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

class ThreeSPNAngulePotential(Potential, GromacsPotentialApi,OpenmmPotentialApi):
    """3SPN bonded potential. 
    
    All bonds have the same force constant, but different equilibrium distances."""
    
    def __init__(self,):
        """Initialise potential.

        Returns
        -------
        None.

        """
        self._k_theta = threespnffgenerator.threespndata.k_theta
        self._openmm_potential = threespnffgenerator.create_angle_potential()
        self._parameters = ["theta"]
        self._function = "Harmonic"
        
    @property
    def constants(self):
        ""
        return {"k_theta":self._k_theta}
    
    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "BONDED", "ThreeSPNAnglePotential"
    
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
    
    def add_force(self, particle1=None, particle2=None, particle3=None):
        ""
        theta_0 = self._get_theta_0(particle1, particle2, particle3).value_in_unit(unit.degree)
        self.openmm_potential.addAngle(particle1.id, particle2.id, particle3.id,
                                       theta_0, self._k_theta.value_in_unit(unit.kilojoule_per_mole / unit.radian**2))
    
    def _get_theta_0(self, particle1, particle2, particle3):
        ""
        angle_key = particle1.name + particle2.name + particle3.name
        return threespndata.EQUILIBRIUM_BOND_ANGLES[angle_key]
    
    def initalise_globalparameters(self):
        """Initialise global parameters for bond: none are required. Nothing is done.

        Returns
        -------
        None.

        """
     
    
        
    def to_itp(self, particle1=None, particle2=None, particle3=None):
        ""
        theta_0 = self._get_theta_0(particle1, particle2, particle3).value_in_unit(unit.degree)
        itp_line = '{:d} \t {:d} \t {:d} \t {:d} \t {:.3f} \t {:.3f}'.format(particle1.id+1,
                                                                particle2.id+1,
                                                                particle3.id+1,
                                                                1,
                                                                theta_0, self._k_theta.value_in_unit(unit.kilojoule_per_mole / unit.radian**2))
        return itp_line

    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}