# -*- coding: utf-8 -*-
"""
OnebpaAnglePotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import bpmsimulator.forcefieldmakers.onebpaffgenerator as onebpaffgenerator
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.gromacsapi import GromacsPotentialApi
from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaAnglePotential(Potential,GromacsPotentialApi,OpenmmPotentialApi):
    """Angular potential for interactions betwween 1BPA monomers.
    
    """
    
    def __init__(self, **kwargs):
        ""
        
        self._parameters = ["theta"]
        self._function = "tabulated"
        self._openmm_potential = onebpaffgenerator.create_angle_potential()
        self._angle_map ={1:0,
                          2:1,
                          3:2,
                          12:3,
                          22:4,
                          32:5}

    def __repr__(self):
        ""
        return f"potential.onebpa.{self.__class__.__name__}()"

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
        return "ANGULAR", "OnebpaAnglePotential"
    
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
    
    def add_force(self, particle1, particle2, particle3):
        ""
        
        self.openmm_potential.addBond([particle1.id, particle2.id, particle3.id],
                                      [self._openmm_angle_mapping(particle1, particle2, particle3)])
    
    def _openmm_angle_mapping(self, particle1, particle2, particle3):
        ""
        angle_type = self._angle_type(particle1, particle2, particle3)
        return self._angle_map[angle_type]
        
    def initalise_globalparameters(self):
        ""
        
    
    def to_itp(self, particle1=None, particle2=None, particle3=None):
        ""
        angle_type = self._angle_type(particle1, particle2, particle3)
        
        itp_line = '{:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d}'.format(particle1.id+1,
                                                                particle2.id+1,
                                                                particle3.id+1,
                                                                8,
                                                                angle_type, 1)
        return itp_line
        
    def _angle_type(self,particle1, particle2, particle3):
        ""
        if self._particle_class(particle3) != 2:
            return self._particle_class(particle2)
        else:
            return int("{}{}".format(self._particle_class(particle2),
                                     self._particle_class(particle3)))
    
    def _particle_class(self, particle):
        ""
        if particle.name == "GLY":
            return 1
        elif particle.name == "PRO":
            return 2
        else:
            return 3
    
    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}