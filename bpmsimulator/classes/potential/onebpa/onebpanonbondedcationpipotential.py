# -*- coding: utf-8 -*-
"""
OnebpaNonbondedCationPiPotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import bpmsimulator.forcefieldmakers.onebpaffgenerator as onebpaffgenerator
import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential
# from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi, OpenmmNonBondedPotential
from bpmsimulator.classes.abstract.gromacsapi import GromacsNonbondedPotentialApi
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaNonbondedCationPiPotential(Potential,NonBondedPotential, GromacsNonbondedPotentialApi):
    """Nonbonded potential for interactions betwween 1BPA Cation-Pi monomers.
    
    """
    
    def __init__(self, ion_concentration, temperature):
        ""
        kappa =coulombcalc.kappa_calc(c=ion_concentration, T=temperature)
        self._ion_concentration = ion_concentration
        self._temperature = temperature
        self._function = "" # TODO update this with full functional form for reference- use OpenMM syntax
        self._parameters = ["r"]
    
    def __repr__(self):
        ""
        return f"potential.onebpa.{self.__class__.__name__}({self._ion_concentration}, {self._temperature})"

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
        return "NONBONDED", "OnebpaNonbondedCationPiPotential"
    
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
        return onebpadata.create_cat_pi_forcefieldtable()


    def create_tabulated_nonbonded_potentials(self, filename, **kwargs):
        "" # Create tabulated (.xvg) potential files for nonbonded interactions.
        onebpadata.get_cationpipairpotential_filename(kwargs.get("catpifilename", "nonbondedtable_RK_FYW.xvg"),
                                                          ion_conc=self._ion_concentration,
                                                          temperature=self._temperature,
                                                          rm=kwargs.get("rm", onebpadata.r_catpi))
        return onebpadata.get_nonbonded_potential_filename(filename,
                                                               ion_conc=self._ion_concentration,
                                                               temperature=self._temperature,
                                                               sigma=kwargs.get("sigma", 0.6))
    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}