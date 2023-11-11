# -*- coding: utf-8 -*-
"""
Bonding potential class.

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


class OneBPSBondedPotential(Potential, GromacsPotentialApi):
    """Uniform harmonic bond potential."""

    def __init__(self, kb=onebps_data.K_b):
        """"""
        self._kb = kb
        self._b0 = onebps_data.EQUILIBRIUM_BOND_LENGTHS
        self._parameters = ["r"]
        self._function = "kb(r-b0)^2"

    def __repr__(self):
        """"""
        kb = self._kb        
        return f"potential.onebps.{self.__class__.__name__}(kb={kb})"

    @property
    def constants(self):
        """"""
        return {}
    
    def initalise_globalparameters(self):
        """Initialise global parameters for bond: none are required. Nothing is done.

        Returns
        -------
        None.

        """

    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "BONDED", "OneBPSBondedPotential"

    @property
    def functional_form(self):
        """"""
        return self._function

    @property
    def parameters(self):
        """"""
        return self._parameters

    def to_itp(self, particle1=None, particle2=None):
        """Specify the particles to write a bond for.


        Check that both particles are sugar beads (naming convention has them
        being 2 characters long and starting with S). If not the case it assumes
        a protein-saccharide connection.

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
        if all([len(particle.name)==2 and particle.name[0]=="S" for particle in [particle1, particle2]]):
            
            bond_name = particle1.name[1] + particle2.name[1]
        else:
            bond_name = "glycosylation"
        kb = self._kb
        b0 = self._b0[bond_name]
        itp_line = f"{particle1.id+1:d} \t {particle2.id+1:d} \t {1:d} \t {b0:.3f} \t {kb:.3f}"
        # Above line assumes that harmoic potential is defined by number 1 in GROMACS.
        return itp_line

    def _get_b0(self, particle1=None, particle2=None):
        """"""
        name = f"{particle1.name[-1]}{particle2.name[-1]}"
        return onebps_data.EQUILIBRIUM_BOND_LENGTHS[name]

    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
