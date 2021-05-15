# -*- coding: utf-8 -*-
"""
ThreebpnnonBondedPotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import bpmsimulator.forcefieldmakers.threebpnffgenerator as threebpnffgenerator
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential
# from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi, OpenmmNonBondedPotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class ThreebpnNonbondedPotential(Potential,NonBondedPotential):
    """Non-bonded potential for interactions betwween 3BPN monomers.
    
    """
    
    def __init__(self,ion_concentration, temperature):
        ""
        kappa = threebpnffgenerator.onebpapot.ioncalc(c=ion_concentration, T=temperature)
        # self._openmm_potential = threebpnffgenerator.create_dispersion_potentail()
        self._function = ""
        self._parameters = ["r"]
    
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
        return "NONBONDED", "ThreebpnNonbondedPotential"
    
    @property
    def functional_form(self):
        ""
        return self._function
    
    @property
    def parameters(self):
        ""
        return self._parameters
    
   
    def initalise_globalparameters(self):
        ""
            
    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}