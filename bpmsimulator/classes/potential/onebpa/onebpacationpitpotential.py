# -*- coding: utf-8 -*-
"""
OnebpaColoumbPotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import bpmsimulator.forcefieldmakers.onebpaffgenerator as onebpaffgenerator
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential
from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaCationPiPotential(Potential, NonBondedPotential, OpenmmPotentialApi):
    """Cation-pi potential for interactions betwween 1BPA monomers.

    This is for interactions between positiviely charged residues (R,K) and
    aromatic residues (F,Y,W).

    """

    def __init__(
        self,
    ):
        """"""

        self._openmm_potential = onebpaffgenerator.create_cation_pi_potential()
        self._function = self.openmm_potential.getEnergyFunction()
        self._parameters = ["r", "epsilon_cp"]
        self._bead_mapping = {
            "LYS": 0,
            "ARG": 1,
            "PHE": 2,
            "TYR": 3,
            "TRP": 4,
        }

    def __repr__(self):
        """"""
        return f"potential.onebpa.{self.__class__.__name__}()"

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
        return "DISPERSION", "OnebpaCationPiPotential"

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

    def add_force(
        self,
        particle1,
    ):
        """"""

        ordered_parameters = [self._bead_mapping[particle1.name]]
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
