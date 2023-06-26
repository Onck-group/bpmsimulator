# -*- coding: utf-8 -*-
"""
Bonding potential class.

:Authors:
    Saber Shakibi <sbr-shakibi>
"""


import logging
import openmm as mm
from openmm.unit.quantity import Quantity
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.gromacsapi import GromacsPotentialApi
from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class HarmonicAnglePotential(Potential, GromacsPotentialApi, OpenmmPotentialApi):
    """Harmonic angle potential.

    All particles have the same radius and force constant."""

    def __init__(self, ka, theta0,function_type=1):
        """"""
        self._ka = ka
        self._theta0 = theta0 
        self._function_type=function_type
        self._openmm_potential = None

    def __repr__(self):
        """"""
        return f"potential.{self.__class__.__name__}({self._ka}, {self._theta0})"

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

    @property
    def openmm_potential(self):
        """"""
        return self._openmm_potential

    def add_force(self, particle1=None, particle2=None, particle3=None):
        """"""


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
            particle1.id + 1, particle2.id + 1, particle3.id + 1, function_type, theta0, ka
        )
        return itp_line
    
    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "function_type": self.function_type,
        }
class HarmonicDihedralPotential(Potential, GromacsPotentialApi, OpenmmPotentialApi):
    """Harmonic dihedral potential.

    All particles have the same radius and force constant."""

    def __init__(self, kd, phi0,function_type=1,multiplicity=None):
        """"""
        self._kd = kd
        self._phi0 = phi0
        self._function_type=function_type
        self._multiplicity=multiplicity
        self._openmm_potential = None

    def __repr__(self):
        """"""
        return f"potential.{self.__class__.__name__}({self._ka}, {self._phi0})"

    @property
    def constants(self):
        """"""
        return {"kd": self._kd, "phi0": self._phi0}

    @property
    def function_type(self):
        """"""
        return self._function_type

    @property
    def multiplicity(self):
        """"""
        return self._multiplicity

    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "DIHEDRAL", "DihedralPotential"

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

    def add_force(self, particle1=None, particle2=None, particle3=None, particle4=None):
        """"""


    def initalise_globalparameters(self):
        """Initialise global parameters for bond: none are required. Nothing is done.

        Returns
        -------
        None.

        """

    def to_itp(self, particle1=None, particle2=None, particle3=None, particle4=None):
        """Specify the particles to write an angle for.

        Parameters
        ----------
        particle1 : TYPE, optional
            DESCRIPTION. The default is None.
        particle2 : TYPE, optional
            DESCRIPTION. The default is None.
        particle3 : TYPE, optional
            DESCRIPTION. The default is None.
        particle4 : TYPE, optional
            DESCRIPTION. The default is None.

        Returns
        -------
        None.

        """
        kd = self._kd
        phi0 = self._phi0
        function_type=self._function_type
        itp_line = "{:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:.3f} \t {:.3f}".format(
            particle1.id + 1, particle2.id + 1, particle3.id + 1, particle4.id + 1, function_type, phi, ka
        )
        return itp_line
    
    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "function_type": self.function_type,
        }
