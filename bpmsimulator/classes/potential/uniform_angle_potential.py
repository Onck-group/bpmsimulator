# -*- coding: utf-8 -*-
"""
Bonding potential class.

:Authors:
    Saber Shakibi <sbr-shakibi>
"""


import logging
from openmm.unit.quantity import Quantity
from openmm import unit
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.gromacsapi import GromacsPotentialApi

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class HarmonicAnglePotential(Potential, GromacsPotentialApi):
    """Harmonic angle potential.

    All particles have the same radius and force constant."""

    def __init__(self, ka, theta0,function_type=1):
        """"""
        self._ka = ka if isinstance(ka, Quantity) else ka * unit.kilojoule_per_mole / unit.radian**2 
        self._theta0 = theta0 if isinstance(theta0, Quantity) else theta0 *unit.degree
        self._function_type=function_type
        self._parameters=["theta"]
        self._function = "Harmonic"

    def __repr__(self):
        """"""
        return f"potential.{self.__class__.__name__}({self._ka.value_in_unit(unit.kilojoule_per_mole / unit.radian**2 )}, {self._theta0.value_in_unit(unit.degree)})"

    @property
    def constants(self):
        """"""
        return {"ka": self._ka, "theta0": self._theta0}

    @property
    def function_type(self):
        """"""
        return self._function_type

    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "ANGLE", "HarmonicAnglePotential"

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
        """Specify the particles to write an angle for.

        Parameters
        ----------
        particle1 : TYPE, optional
            DESCRIPTION. The default is None.
        particle2 : TYPE, optional
            DESCRIPTION. The default is None.
        particle3 : TYPE, optional
            DESCRIPTION. The default is None.

        Returns
        -------
        None.

        """
        ka = self._ka
        theta0 = self._theta0
        function_type=self._function_type
        itp_line = "{:d} \t {:d} \t {:d} \t {:d} \t {:.3f} \t {:.3f}".format(
            particle1.id + 1, particle2.id + 1, particle3.id + 1, function_type, 
            theta0.value_in_unit(unit.degree), 
            ka.value_in_unit(unit.kilojoule_per_mole / unit.radian**2 )
        )
        return itp_line
    
    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "functional_form": self._function,
            "function_type": self.function_type,
            "potential_type": self.potential_type
        }

