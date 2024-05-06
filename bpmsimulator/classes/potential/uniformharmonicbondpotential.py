# -*- coding: utf-8 -*-
"""
Bonding potential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import openmm as mm
from openmm import unit
from openmm.unit.quantity import Quantity
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.gromacsapi import GromacsPotentialApi
from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class UniformHarmonicBondPotential(Potential, GromacsPotentialApi, OpenmmPotentialApi):
    """Uniform harmonic bond potential.

    All particles have the same radius and force constant."""

    def __init__(self, kb, b0):
        """"""
        self._kb = kb if isinstance(kb, Quantity) else kb * unit.kilojoule_per_mole / unit.nanometer**2
        self._b0 = b0 if isinstance(b0, Quantity) else b0 * unit.nanometer
        self._parameters = ["r"]
        self._function = "kb(r-b0)^2"
        potential = mm.HarmonicBondForce()
        potential.setForceGroup(1)
        self._openmm_potential = potential

    def __repr__(self):
        """"""
        return f"potential.{self.__class__.__name__}({self._kb.value_in_unit(unit.kilojoule_per_mole / unit.nanometer **2)}, {self._b0.value_in_unit(unit.nanometer)})"

    @property
    def constants(self):
        """"""
        return {"kb": self._kb, "b0": self._b0}

    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "BONDED", "UniformHarmonicBondPotential"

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

    def add_force(self, particle1=None, particle2=None):
        """"""
        self.openmm_potential.addBond(particle1.id, particle2.id, self._b0, self._kb)

    def initalise_globalparameters(self):
        """Initialise global parameters for bond: none are required. Nothing is done.

        Returns
        -------
        None.

        """

    def to_itp(self, particle1=None, particle2=None):
        """Specify the particles to write a bond for.

        Parameters
        ----------
        particle1 : TYPE, optional
            DESCRIPTION. The default is None.
        particle2 : TYPE, optional
            DESCRIPTION. The default is None.

        Returns
        -------
        None.

        """
        kb = self._kb.value_in_unit(unit.kilojoule_per_mole / unit.nanometer**2)
        b0 = self._b0.value_in_unit(unit.nanometer)
        itp_line = "{:d} \t {:d} \t {:d} \t {:.3f} \t {:.3f}".format(
            particle1.id + 1, particle2.id + 1, 1, b0, kb
        )
        return itp_line

    def constraint_to_itp(self, constraint_data):
        """"""
        particle1 = constraint_data[0] + 1
        particle2 = constraint_data[1] + 1
        kb = self._kb.value_in_unit(unit.kilojoule_per_mole / unit.nanometer**2)
        distance = constraint_data[2]
        return f"{particle1:d} \t {particle2:d} \t {1:d} \t {distance:E} \t {kb:.3f}"

    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
