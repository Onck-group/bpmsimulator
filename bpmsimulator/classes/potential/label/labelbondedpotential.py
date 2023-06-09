# -*- coding: utf-8 -*-
"""
Bonding potential class.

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


class LabelBondedPotential(Potential, GromacsPotentialApi):
    """Uniform harmonic bond potential."""

    def __init__(self, kb=labeldata.k_b):
        """"""
        if isinstance(kb, float) or isinstance(kb, int):
            kb = kb * unit.kilojoule_per_mole / unit.nanometer**2
        self._kb = kb
        self._b0 = labeldata.EQUILIBRIUM_BOND_LENGTHS
        self._parameters = ["r"]
        self._function = "kb(r-b0)^2"

    def __repr__(self):
        """"""
        kb = self._kb.value_in_unit(unit.kilojoule_per_mole / unit.nanometer**2)
        return f"potential.label.{self.__class__.__name__}(kb={kb})"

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
        return "BONDED", "LabelBondedPotential"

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
        b0 = self._get_b0(particle1=particle1, particle2=particle2).value_in_unit(
            unit.nanometer
        )
        itp_line = f"{particle1.id+1:d} \t { particle2.id+1:d} \t {1:d} \t {b0:.3f} \t {kb:.3f}"
        return itp_line

    def _get_b0(self, particle1=None, particle2=None):
        """"""
        if particle1.name[0] == particle2.name[0] and all([len(particle1.name) == 2, len(particle2.name) == 2]):
            name = f"{particle1.name[-1]}{particle2.name[-1]}"
        else:
            name = "PROTEIN"
        return labeldata.EQUILIBRIUM_BOND_LENGTHS[name]

    def constraint_to_itp(self, constraint_data):
        """"""
        particle1 = constraint_data[0] + 1
        particle2 = constraint_data[1] + 1
        distance = constraint_data[2]
        kb = self._kb.value_in_unit(unit.kilojoule_per_mole / unit.nanometer**2)
        return f"{particle1:d} {particle2:d} {6:d} {distance:E} {kb:.3f}"

    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
