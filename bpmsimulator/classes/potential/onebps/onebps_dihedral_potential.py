# -*- coding: utf-8 -*-
"""
OnebpsDihedralPotential class.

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


class OneBPSDihedralPotential(Potential, GromacsPotentialApi):
    """Dihedral potential for interactions betwween 1BPS monomers."""

    def __init__(self, **kwargs):
        """"""

        self._parameters = ["phi"]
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
        return "DIHEDRAL", "OnebpsDihedralPotential"

    @property
    def functional_form(self):
        """"""
        return self._function

    @property
    def parameters(self):
        """"""
        return self._parameters

    def _torsion_parameters_resolver(self, particle1, particle2, particle3, particle4):
        """"""
        dihedral_type = self._dihedral_type(particle1, particle2, particle3, particle4)
        return [self._torsion_map[dihedral_type]]

    def initalise_globalparameters(self):
        """"""

    def to_itp(self, particle1=None, particle2=None, particle3=None, particle4=None):
        """"""
        dihedral_type = self._dihedral_type(particle1, particle2, particle3, particle4)
        if dihedral_type is None:
            return None

        itp_line = "{:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d}".format(
            particle1.id + 1,
            particle2.id + 1,
            particle3.id + 1,
            particle4.id + 1,
            8,
            dihedral_type,
            1,
        )
        # Above line assumes that tabulated potential is defined by number 8 in GROMACS.
        return itp_line

    def _dihedral_type(self, particle1, particle2, particle3, particle4):
        """"""
        name = particle1.name[1]+particle2.name[1]+particle3.name[1]+particle4.name[1]
        
        return onebps_data.Dihedral_tabulated_potentials.get(name, None)


    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
