# -*- coding: utf-8 -*-
"""
Angle potential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging

from openmm import unit
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.gromacsapi import GromacsPotentialApi
from bpmsimulator.information import labeldata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class LabelAnglePotential(Potential, GromacsPotentialApi):
    """Label Angle potential.

    All bonds have the same force constant, but different equilibrium angles."""

    def __init__(
        self,
    ):
        """Initialise potential.

        Returns
        -------
        None.

        """
        self._k_theta = labeldata.k_theta
        self._parameters = ["theta"]
        self._function = "Harmonic"

    def __repr__(self):
        """"""
        return f"potential.label.{self.__class__.__name__}()"

    @property
    def constants(self):
        """"""
        return {"k_theta": self._k_theta}

    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "ANGULAR", "LabelAnglePotential"

    @property
    def functional_form(self):
        """"""
        return self._function

    @property
    def parameters(self):
        """"""
        return self._parameters

    def _get_theta_0(self, particle1, particle2, particle3):
        """"""
        if (all([particle1.name[0] == particle2.name[0],
                 particle2.name[0] == particle3.name[0],])
            and all([len(particle1.name) == 2, len(particle2.name) == 2, len(particle3.name) == 2])):
            angle_key = particle1.name[-1] + particle2.name[-1] + particle3.name[-1]
        else:
            angle_key = "PROTEIN"
            
        return labeldata.EQUILIBRIUM_BOND_ANGLES[angle_key]

    def initalise_globalparameters(self):
        """Initialise global parameters for bond: none are required. Nothing is done.

        Returns
        -------
        None.

        """

    def to_itp(self, particle1=None, particle2=None, particle3=None):
        """"""
        
        theta_0 = self._get_theta_0(particle1, particle2, particle3).value_in_unit(
            unit.degree
            )
        itp_line = "{:d} \t {:d} \t {:d} \t {:d} \t {:.3f} \t {:.3f}".format(
            particle1.id + 1,
            particle2.id + 1,
            particle3.id + 1,
            1,
            theta_0,
            self._k_theta.value_in_unit(unit.kilojoule_per_mole / unit.radian**2),
        )
        return itp_line

    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
