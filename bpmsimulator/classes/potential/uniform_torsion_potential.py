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



class UniformDihedralPotential(Potential, GromacsPotentialApi):
    """Sinusoidal dihedral potential.

    All particles have the same radius and force constant."""

    def __init__(self, kd, phi0,function_type=1,multiplicity=None):
        """"""
        self._kd = kd if isinstance(kd, Quantity) else kd * unit.kilojoule_per_mole
        self._phi0 = phi0 if isinstance(phi0, Quantity) else phi0 *unit.degree
        self._function_type=function_type
        self._multiplicity=multiplicity
        self._parameters=["phi"]
        self._function = "Sinusoidal"

    def __repr__(self):
        """"""
        return f"potential.{self.__class__.__name__}({self._kd.value_in_unit(unit.kilojoule_per_mole)}, {self._phi0.value_in_unit(unit.degree)})"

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
            particle1.id + 1, particle2.id + 1, particle3.id + 1, particle4.id + 1, function_type,
            phi0.value_in_unit(unit.degree),
            kd.value_in_unit(unit.kilojoule_per_mole)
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
