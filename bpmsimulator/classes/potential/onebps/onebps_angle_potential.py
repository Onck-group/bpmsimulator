# -*- coding: utf-8 -*-
"""
Angle potential class.

:Authors:
    Saber Shakibi <sbr-shakibi>
"""


import logging

from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.gromacsapi import GromacsPotentialApi
import bpmsimulator.information.onebps_data as onebps_data

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OneBPSAnglePotential(Potential, GromacsPotentialApi):
    """1BPS Angle potential.

    All bonds have the same force constant, but different equilibrium angles."""

    def __init__(
        self,
    ):
        """Initialise potential.

        Returns
        -------
        None.

        """
        self._parameters = ["theta"]
        self._function = "tabular"

    def __repr__(self):
        """"""
        return f"potential.onebps.{self.__class__.__name__}()"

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
        return "ANGULAR", "OneBPSAnglePotential"

    @property
    def functional_form(self):
        """"""
        return self._function

    @property
    def parameters(self):
        """"""
        return self._parameters

    def initalise_globalparameters(self):
        """Initialise global parameters for bond: none are required. Nothing is done.

        Returns
        -------
        None.

        """


    def to_itp(self, particle1=None, particle2=None, particle3=None):
        """"""
        angle_type = self._angle_type(particle1, particle2, particle3)
        if angle_type is None:
            return None
        itp_line = "{:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d}".format(
            particle1.id + 1, particle2.id + 1, particle3.id + 1, 8, angle_type, 1
        )
        # Above line assumes that tabulated potentials are designated by 8 in GROMACS
        return itp_line

    def _angle_type(self, particle1, particle2, particle3):
        """"""
        name = particle1.name[1]+particle2.name[1]+particle3.name[1]
        return onebps_data.Angle_tabulated_potentials.get(name, None)

    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
