# -*- coding: utf-8 -*-
"""
OnebpaColoumbPotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import bpmsimulator.forcefieldmakers.threebpnffgenerator as threebpnffgenerator
import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential
from bpmsimulator.classes.abstract.openmmapi import (
    OpenmmPotentialApi,
    OpenmmNonBondedPotential,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreebpnCoulombPotential(
    Potential, NonBondedPotential, OpenmmPotentialApi, OpenmmNonBondedPotential
):
    """coulombic potential for interactions betwween 3BPN monomers."""

    def __init__(self, ion_concentration, temperature):
        """"""
        kappa = coulombcalc.kappa_calc(c=ion_concentration, T=temperature)
        self._ion_concentration = ion_concentration
        self._temperature = temperature
        self._openmm_potential = threebpnffgenerator.create_coulombic_potential(kappa)
        self._function = self.openmm_potential.getEnergyFunction()
        self._parameters = ["r"]

    def __repr__(self):
        """"""
        return f"potential.threebpn.{self.__class__.__name__}({self._ion_concentration}, {self._temperature})"

    @property
    def constants(self):
        """"""
        return {}

    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "COULOMBIC", "ThreebpnCoulombPotential"

    @property
    def functional_form(self):
        """"""
        return self._function

    @property
    def parameters(self):
        """"""
        return self._parameters

    @property
    def openmm_potential(self):
        """"""
        return self._openmm_potential

    def initalise_globalparameters(self):
        """"""

    def add_force(self, particle1):
        """"""
        ordered_parameters = [particle1.charge]
        self.openmm_potential.addParticle(ordered_parameters)

    def add_exclusion(self, particle1, particle2):
        """"""
        self.openmm_potential.addExclusion(particle1.id, particle2.id)

    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
