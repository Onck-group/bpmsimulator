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
from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi
import bpmsimulator.information.threespndata as threespndata
import bpmsimulator.forcefieldmakers.threespnffgenerator as threespnffgenerator

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreeSPNBondedPotential(Potential, GromacsPotentialApi, OpenmmPotentialApi):
    """3SPN bonded potential.

    All bonds have the same force constant, but different equilibrium distances."""

    def __init__(
        self,
    ):
        """Initialise potential.

        Returns
        -------
        None.

        """
        self._k_b = threespnffgenerator.threespndata.k_b
        self._openmm_potential = threespnffgenerator.create_bonded_potential()
        self._parameters = ["r"]
        self._function = self._openmm_potential.getEnergyFunction()

    @property
    def constants(self):
        """"""
        return {"k_b": self._k_b}

    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "BONDED", "ThreeSPNBondPotential"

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
        parameters = [
            self._get_r0_in_angstroms(particle1, particle2).value_in_unit(
                unit.nanometer
            )
        ]
        self.openmm_potential.addBond(particle1.id, particle2.id, parameters)

    def initalise_globalparameters(self):
        """Initialise global parameters for bond: none are required. Nothing is done.

        Returns
        -------
        None.

        """

    def _get_bond_type_key(self, particle1, particle2):
        """"""
        bond_length_key = particle1.name + particle2.name
        if bond_length_key == "SP":
            bond_length_key = "SP3"
        elif bond_length_key == "PS":
            bond_length_key = "P5S"
        return bond_length_key

    def _get_r0_in_angstroms(self, particle1, particle2):
        """"""

        return threespndata.EQUILIBRIUM_BOND_LENGTHS[
            self._get_bond_type_key(particle1, particle2)
        ]

    def _get_table_type(self, particle1, particle2):
        """"""
        return threespndata.BOND_TYPE_MAP[self._get_bond_type_key(particle1, particle2)]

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
        table_number = self._get_table_type(particle1, particle2)
        itp_line = "{:d} \t {:d} \t {:d} \t {:d} \t {:.3f}".format(
            particle1.id + 1, particle2.id + 1, 8, table_number, 1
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
