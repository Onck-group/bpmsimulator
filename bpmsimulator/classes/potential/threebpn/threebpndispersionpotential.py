# -*- coding: utf-8 -*-
"""
OnebpaDispersionPotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import bpmsimulator.forcefieldmakers.threebpnffgenerator as threebpnffgenerator
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential
from bpmsimulator.classes.abstract.openmmapi import (
    OpenmmPotentialApi,
    OpenmmNonBondedPotential,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreebpnDispersionPotential(
    Potential, NonBondedPotential, OpenmmPotentialApi, OpenmmNonBondedPotential
):
    """Dispersion potential for interactions betwween 1BPA monomers."""

    def __init__(self):
        """"""

        self._openmm_potential = threebpnffgenerator.create_dispersion_potentail()
        self._function = self.openmm_potential.getEnergyFunction()
        self._parameters = ["r"]

    def __repr__(self):
        """"""
        return f"potential.threebpn.{self.__class__.__name__}()"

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
        return "DISPERSION", "ThreebpnDispersionPotential"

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
        ordered_parameters = [particle1.diameter, particle1.hydrophobicity]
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
