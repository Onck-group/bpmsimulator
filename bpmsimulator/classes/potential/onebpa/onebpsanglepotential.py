# -*- coding: utf-8 -*-
"""
OnebpaAnglePotential class.

:Authors:
    Mark Driver <mdd31>
    Saber Shakibi <sbr-shakibi>
"""


import logging
import bpmsimulator.forcefieldmakers.onebpaffgenerator as onebpaffgenerator
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.gromacsapi import GromacsPotentialApi
from bpmsimulator.information.onebps_data import Angle_tabulated_potentials

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaAnglePotential(Potential, GromacsPotentialApi):
    """Angular potential for interactions betwween 1BPS monosaccharides."""

    def __init__(self, **kwargs):
        """"""

        self._parameters = ["theta"]
        self._function = "tabulated"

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
        return "ANGULAR", "OnebpsAnglePotential"

    @property
    def functional_form(self):
        """"""
        return self._function

    @property
    def parameters(self):
        """"""
        return self._parameters



    def initalise_globalparameters(self):
        """"""

    def to_itp(self, particle1=None, particle2=None, particle3=None):
        """"""
        angle_type = self._angle_type(particle1, particle2, particle3)

        itp_line = "{:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d}".format(
            particle1.id + 1, particle2.id + 1, particle3.id + 1, 8, angle_type, 1
        )
        return itp_line

    def _angle_type(self, particle1, particle2, particle3):
        """table number of angles
        
        inputs:
            three particles
        
        output:
            The table number corresponding to the angle
            
        Note: If you use a name other than G, N, A or S for the monosaccharides this
        might not work correctly.
        
        """
        angle_name=particle1.name[0]+ particle2.name[0] + particle3.name[0]
        
        return Angle_tabulated_potentials[angle_name]

    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
