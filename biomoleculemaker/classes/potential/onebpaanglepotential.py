# -*- coding: utf-8 -*-
"""
OnebpaAnglePotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from biomoleculemaker.classes.abstract.potential import Potential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaAnglePotential(Potential):
    """Angular potential for interactions betwween 1BPA monomers.
    
    """
    
    def __init__(self, **kwargs):
        ""
        
        self._parameters = ["theta"]
        self._function = "tabulated"
        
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
    
    def to_itp(self, particle1=None, particle2=None, particle3=None):
        ""
        angle_type = self._angle_type(particle1, particle2, particle3)
        
        itp_line = '{:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d}'.format(particle1.id,
                                                                particle2.id,
                                                                particle3.id,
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