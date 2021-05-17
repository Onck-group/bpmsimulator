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
from bpmsimulator.classes.abstract.gromacsapi import GromacsNonbondedPotentialApi
import bpmsimulator.information.threebpndata as threebpndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class ThreebpnNonbondedPotential(Potential,NonBondedPotential, GromacsNonbondedPotentialApi):
    """Non-bonded potential for interactions betwween 3BPN monomers.
    
    """
    
    def __init__(self,ion_concentration, temperature):
        ""
        kappa = threebpnffgenerator.onebpapot.ioncalc(c=ion_concentration, T=temperature)
        self._ion_concentration = ion_concentration
        self._temperature = temperature
        # self._openmm_potential = threebpnffgenerator.create_dispersion_potentail()
        self._function = ""
        self._parameters = ["r"]
    
    def __repr__(self):
        ""
        return f"potential.threebpn.{self.__class__.__name__}({self._ion_concentration}, {self._temperature})"
    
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
            
    def create_bead_itp_contents(self, **kwargs):
        "" # Create atomtype and general bead parameter sections.
        return threebpndata.create_nb_forcefieldtable()


    def create_tabulated_nonbonded_potentials(self, filename, **kwargs):
        "" # Create tabulated (.xvg) potential files for nonbonded interactions.
        return threebpndata.get_nonbonded_potential_filename(filename,
                                                               ion_conc=kwargs.get("ion_conc", 150),
                                                               temperature=kwargs.get("temperature", 300),
                                                               sigma=kwargs.get("sigma", 0.6))
    
    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}