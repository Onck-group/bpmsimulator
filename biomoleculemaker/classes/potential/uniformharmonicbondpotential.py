# -*- coding: utf-8 -*-
"""
Bonding potential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from biomoleculemaker.classes.abstract.potential import Potential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class UniformHarmonicBondPotential(Potential):
    """Uniform harmonic bond potential.
    
    All particles have the same radius and force constant."""
    
    def __init__(self, kb, b0):
        ""
        self._kb = kb
        self._b0 = b0
        self._parameters = ["r"]
        self._function = "kb(r-b0)^2"
        
    
    
    @property
    def constants(self):
        ""
        return {"kb":self._kb,
                "b0":self._b0}
    
    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "BONDED", "UniformHarmonicBondPotential"
    
    @property
    def functional_form(self):
        ""
        return self._function
    
    @property
    def parameters(self):
        ""
        return self._parameters
    
    def to_itp(self, particle1=None, particle2=None):
        """Specify the particles to write a bond for.

        Parameters
        ----------
        particle1 : TYPE, optional
            DESCRIPTION. The default is None.
        particle2 : TYPE, optional
            DESCRIPTION. The default is None.

        Returns
        -------
        None.

        """
        itp_line = '{:d} \t {:d} \t {:d} \t {:.3f} \t {:.3f}'.format(particle1.id, particle2.id, 1, self._b0, self._kb)
        return itp_line
    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}